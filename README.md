# 0/1 Knapsack Blitz — exact solver

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/yovmiar19/knapsack-blitz-entry/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/yovmiar19/knapsack-blitz-entry/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

`main.py` (Python 3.13, standard library only) reads the batch in `/input`
and writes the exact optimum value per case to `/output`.

Every case meets at least one published bound — `n*W <= 2e6`,
`n*totalValue <= 2e6`, `n <= 30`, or everything fits — so the solver
dispatches per case between:

- **sum** when every usable item fits;
- **weight-grouped capacity DP** when there are many items and a small
  capacity (per weight, only the `floor(W/w)` most valuable items can ever
  be taken);
- **value DP** (`dp[x]` = lightest weight achieving value `x`) when total
  value is the small dimension;
- **meet-in-the-middle** for small `n`, with subsets encoded as single
  integers `(weight << shift) | value`;
- **Pareto-frontier DP** over encoded states otherwise — on random data the
  frontier stays tiny (hundreds of states where a dense DP needs millions of
  cells). If the frontier explodes (strongly correlated weights/values, where
  more than half of all subsets survive pruning), it aborts to
  meet-in-the-middle or dense capacity DP, whichever the case shape favors.

Dense DP inner loops are fused list comprehensions over growing-width
slices (items sorted by the DP dimension, so early items only touch the
reachable prefix). Parsing is one `map(int, data.split())` over the file.

Validated against brute force on thousands of small instances across all
case shapes, the four public examples, and simulated hidden-test shapes
with independent cross-checks.
