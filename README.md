# Futoshiki Blitz Solver

![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)
![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/hioraeriska/futoshiki-blitz-v7/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/hioraeriska/futoshiki-blitz-v7/reward.svg)

A fast Futoshiki solver in pure Python. Every cell domain is packed into
one big integer as a 9-bit field, so singleton elimination, inequality
bound trimming, and hidden-single detection all run as SWAR operations
on the whole grid at once. Branching picks from the pool of cells with
at most three candidates, preferring the smallest net inequality
degree, and tries values from large to small.

The program reads the batch from the single file in `/input` and writes
the solved grids to the matching file in `/output`. Run by hand with no
`/input` file, it reads standard input and writes standard output.

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/hioraeriska/futoshiki-blitz-v7/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/hioraeriska/futoshiki-blitz-v7/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
