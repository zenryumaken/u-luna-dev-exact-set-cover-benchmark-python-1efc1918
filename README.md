[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/zenryumaken/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/zenryumaken/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

# Exact Set Cover Benchmark (Python) — fastest exact solver

An exact minimum set cover solver in pure Python 3.13 (stdlib only).
It reads a batch of instances (T cases; each `U M` then M subsets) from
`/input/<id>.in` (or `MAKEFUN_INPUT_DIR`) and writes one minimum cover
size per case (or -1) to `/output/<id>.out` (or `MAKEFUN_OUTPUT_DIR`).
Standard input is never read.

Method: maximal-set reduction, rarest-first element relabeling,
water-filled fractional packing weights refined toward the LP dual by
coordinate Newton steps (the violations double as an approximate primal
solution ordering the branch candidates), greedy upper bounds, and a
descending branch-and-bound decision search branching on the rarest
uncovered element with a packing-weight lower bound and failure
memoization over uncovered masks.
