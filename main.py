import os
import sys

# Futoshiki solver.
#
# Every cell domain lives in one big integer: cell i occupies a 9-bit
# field at bit i*9, and value v (1..N) is bit v-1 inside the field.
# The ninth bit of each field is a guard bit that is always zero in a
# domain word; it lets field-wise tricks (collapse a field to its guard
# bit, broadcast a value mask across selected fields by multiplying by
# a sparse ones word) run without bleeding into the neighbouring field.
#
# Propagation is incremental and batched.  Singleton cells are detected
# for the whole grid at once with SWAR arithmetic; each new singleton
# removes its value from every row/column peer in one broadcast
# multiply.  Only inequality endpoints whose domain shrank are queued
# (as a guard-bit mask), and an inequality a < b trims a to the bits
# below b's largest remaining value (a prefix mask) and b to the bits
# above a's smallest remaining value (a suffix mask).  When that
# quiesces, hidden singles are found by folding all rows (and then all
# columns) at once with SWAR once/twice words.  Branching picks from
# the pool of cells with at most three candidates, preferring the
# smallest net inequality degree (out-degree minus in-degree), and
# tries values from large to small.

_CONSTANTS = {}
# _PREFIX[bl] = bits below the highest set bit of a word with bit_length bl.
_PREFIX = (0, 0, 1, 3, 7, 15, 31, 63, 127)
# _SUFFIX_TRIM[low] = bits at or below the single set bit `low`.
_SUFFIX_TRIM = [0] * 129
for _bit in (1, 2, 4, 8, 16, 32, 64, 128):
    _SUFFIX_TRIM[_bit] = (_bit << 1) - 1
_SUFFIX_TRIM = tuple(_SUFFIX_TRIM)
_DIGITS = ("0", "1", "2", "3", "4", "5", "6", "7", "8")


def _constants(n):
    """Per-size SWAR masks, built lazily from formulas on first use."""
    got = _CONSTANTS.get(n)
    if got is not None:
        return got
    m = n * n
    # Geometric-series formulas replicate a field pattern across a row
    # (row_pattern: a one at every field start of one row) or down a
    # column (col_pattern: a one at every row start), so every mask
    # below is a product or shift of those two words.
    row_pattern = ((1 << (9 * n)) - 1) // 0x1FF
    col_pattern = ((1 << (9 * m)) - 1) // ((1 << (9 * n)) - 1)
    ones = row_pattern * col_pattern
    high = ones << 8
    full = (1 << n) - 1
    row_ones = [row_pattern << (r * n * 9) for r in range(n)]
    col_ones = [col_pattern << (c * 9) for c in range(n)]
    peer_ones = [(row_ones[i // n] | col_ones[i % n]) ^ (1 << (i * 9))
                 for i in range(m)]
    # Fold stages for hidden singles: (shift, destination mask,
    # block-start mask), masks expanded to whole 9-bit fields.  A row
    # stage mask is its one-row pattern replicated down the rows; a
    # column stage mask is its one-column pattern replicated across.
    row_stages = []
    col_stages = []
    step = 1
    while step < n:
        dest = 0
        starts = 0
        for c in range(n):
            if c % step == 0:
                starts |= 0x1FF << (c * 9)
            if c % (2 * step) == 0 and c + step < n:
                dest |= 0x1FF << (c * 9)
        row_stages.append((step * 9, dest * col_pattern,
                           starts * col_pattern))
        dest = 0
        starts = 0
        for r in range(n):
            if r % step == 0:
                starts |= 0x1FF << (r * n * 9)
            if r % (2 * step) == 0 and r + step < n:
                dest |= 0x1FF << (r * n * 9)
        col_stages.append((step * n * 9, dest * row_pattern,
                           starts * row_pattern))
        step *= 2
    got = (ones, high, full, peer_ones, row_ones, col_ones,
           row_stages, col_stages, col_ones[0] * 0x1FF, row_ones[0] * 0x1FF)
    _CONSTANTS[n] = got
    return got


def _hidden_singles(dom, n, consts):
    """One hidden-single pass over all rows, then all columns."""
    high, full = consts[1], consts[2]
    row_ones, col_ones = consts[4], consts[5]
    once = dom
    twice = 0
    for shift, dest_mask, start_mask in consts[6]:
        src_once = (once >> shift) & dest_mask
        src_twice = (twice >> shift) & dest_mask
        kept_once = once & start_mask
        twice = (twice & start_mask) | src_twice | (kept_once & src_once)
        once = kept_once | src_once
    hidden = once & ~twice & consts[8]
    if hidden:
        spread = hidden | (hidden << 4)
        spread |= spread << 2
        spread |= spread << 1
        spread |= spread << 1
        word = spread & high
        while word:
            low = word & -word
            word ^= low
            i = (low.bit_length() - 9) // 9
            mask = (hidden >> (i * 9)) & full
            broadcast = mask * row_ones[i // n]
            hits = dom & broadcast
            spread = hits | (hits << 4)
            spread |= spread << 2
            spread |= spread << 1
            spread |= spread << 1
            expand = ((spread & high) >> 8) * 0x1FF
            dom &= broadcast | ~expand
    once = dom
    twice = 0
    for shift, dest_mask, start_mask in consts[7]:
        src_once = (once >> shift) & dest_mask
        src_twice = (twice >> shift) & dest_mask
        kept_once = once & start_mask
        twice = (twice & start_mask) | src_twice | (kept_once & src_once)
        once = kept_once | src_once
    hidden = once & ~twice & consts[9]
    if hidden:
        spread = hidden | (hidden << 4)
        spread |= spread << 2
        spread |= spread << 1
        spread |= spread << 1
        word = spread & high
        while word:
            low = word & -word
            word ^= low
            i = (low.bit_length() - 9) // 9
            mask = (hidden >> (i * 9)) & full
            broadcast = mask * col_ones[i]
            hits = dom & broadcast
            spread = hits | (hits << 4)
            spread |= spread << 2
            spread |= spread << 1
            spread |= spread << 1
            expand = ((spread & high) >> 8) * 0x1FF
            dom &= broadcast | ~expand
    return dom


def _propagate(dom, queued, processed, adj, endpoints, n, consts):
    """Propagate to a fixed point; return (dom, processed, multi) or None.

    queued and processed are guard-bit masks: queued holds inequality
    endpoints whose domain shrank, processed holds singleton cells whose
    peer elimination has already been applied, and multi holds the cells
    that still have at least two candidates.
    """
    ones, high, full, peer_ones = consts[0], consts[1], consts[2], consts[3]
    prefix = _PREFIX
    suffix_trim = _SUFFIX_TRIM
    while True:
        while True:
            # Batch-detect singleton and empty fields for the whole grid.
            # (dom | high) - ones keeps the guard bit exactly where the
            # field is non-zero, and its low bits are field - 1 there, so
            # dom & that is non-zero exactly in multi-value fields.
            shifted = (dom | high) - ones
            if shifted & high != high:
                return None
            word = dom & shifted
            spread = word | (word << 4)
            spread |= spread << 2
            spread |= spread << 1
            spread |= spread << 1
            multi = spread & high
            fresh = high & ~multi & ~processed
            diff = 0
            if fresh:
                processed |= fresh
                word = fresh
                while word:
                    low = word & -word
                    word ^= low
                    i = (low.bit_length() - 9) // 9
                    cell = (dom >> (i * 9)) & full
                    removal = cell * peer_ones[i]
                    diff |= dom & removal
                    dom &= ~removal
                if diff:
                    spread = diff | (diff << 4)
                    spread |= spread << 2
                    spread |= spread << 1
                    spread |= spread << 1
                    queued |= spread & high & endpoints
            if not queued and not diff:
                break
            while queued:
                low = queued & -queued
                queued ^= low
                i = (low.bit_length() - 9) // 9
                for a, b, sa, sb, ga, gb in adj[i]:
                    da = (dom >> sa) & full
                    db = (dom >> sb) & full
                    trim = da & ~prefix[db.bit_length()]
                    trim_b = db & suffix_trim[da & -da]
                    if trim or trim_b:
                        dom &= ~((trim << sa) | (trim_b << sb))
                        if trim:
                            queued |= ga
                        if trim_b:
                            queued |= gb
        if not multi:
            return dom, processed, multi
        narrowed = _hidden_singles(dom, n, consts)
        if narrowed == dom:
            return dom, processed, multi
        diff = dom ^ narrowed
        spread = diff | (diff << 4)
        spread |= spread << 2
        spread |= spread << 1
        spread |= spread << 1
        queued |= spread & high & endpoints
        dom = narrowed


def _solve(dom, processed, multi, adj, endpoints, net, n, consts):
    full = consts[2]
    if not multi:
        return dom
    best = -1
    best_net = 99
    best_size = 99
    fallback = -1
    fallback_size = 99
    fallback_net = 99
    word = multi
    while word:
        low = word & -word
        word ^= low
        i = (low.bit_length() - 9) // 9
        size = ((dom >> (i * 9)) & full).bit_count()
        degree = net[i]
        if size <= 3 and (degree < best_net
                          or degree == best_net and size < best_size):
            best = i
            best_net = degree
            best_size = size
        if size < fallback_size or size == fallback_size and degree < fallback_net:
            fallback = i
            fallback_size = size
            fallback_net = degree
    i = best if best >= 0 else fallback
    shift = i * 9
    cell = (dom >> shift) & full
    cleared = dom & ~(full << shift)
    queued = endpoints & (1 << (shift + 8))
    while cell:
        bit = 1 << (cell.bit_length() - 1)
        cell ^= bit
        got = _propagate(cleared | (bit << shift), queued, processed,
                         adj, endpoints, n, consts)
        if got is not None:
            solved = _solve(got[0], got[1], got[2], adj, endpoints, net, n, consts)
            if solved is not None:
                return solved
    return None


def solve_batch(nums):
    pos = 1
    out = []
    append = out.append
    digits = _DIGITS
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        consts = _constants(n)
        full = consts[2]
        dom = consts[0] * full
        m = n * n
        for i in range(m):
            given = nums[pos + i]
            if given:
                shift = i * 9
                dom = (dom & ~(full << shift)) | ((1 << (given - 1)) << shift)
        pos += m
        adj = [[] for _ in range(m)]
        net = [0] * m
        endpoints = 0
        for _ in range(k):
            a = nums[pos] * n + nums[pos + 1]
            b = nums[pos + 2] * n + nums[pos + 3]
            pos += 4
            pair = (a, b, a * 9, b * 9, 1 << (a * 9 + 8), 1 << (b * 9 + 8))
            adj[a].append(pair)
            adj[b].append(pair)
            net[a] += 1
            net[b] -= 1
            endpoints |= pair[4] | pair[5]
        got = _propagate(dom, endpoints, 0, adj, endpoints, n, consts)
        solved = _solve(got[0], got[1], got[2], adj, endpoints, net, n, consts)
        values = []
        word = solved
        for _ in range(m):
            values.append((word & full).bit_length())
            word >>= 9
        get = digits.__getitem__
        for r in range(n):
            append(" ".join(map(get, values[r * n:(r + 1) * n])))
    return "\n".join(out) + "\n"


def main():
    names = []
    if os.path.isdir("/input"):
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as handle:
            data = handle.read()
        text = solve_batch(list(map(int, data.split())))
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as handle:
            handle.write(text)
    else:
        data = sys.stdin.buffer.read()
        if data.split():
            sys.stdout.write(solve_batch(list(map(int, data.split()))))


if __name__ == "__main__":
    main()
