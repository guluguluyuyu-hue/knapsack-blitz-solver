# 0/1 Knapsack Blitz: Fastest Solver Wins

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/guluguluyuyu-hue/knapsack-blitz-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/guluguluyuyu-hue/knapsack-blitz-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

An exact 0/1 knapsack solver in Python 3.13 (standard library only), built
for the make.fun bounty `u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313`
(referral code `b55cwpv7`). It reads the batch of cases from the only file in
`/input` (`<id>.in`) and writes one maximum-value line per case to
`/output/<id>.out`.

## How it picks a method per case

Every case meets at least one of the bounty's bounds (n = usable items):
`n * W <= 2e6`, `n * total value <= 2e6`, `n <= 30`, or all usable items fit.
The solver estimates the cost of each guaranteed method and chooses:

- **All usable items fit** — the answer is the sum of their values.
- **Many items, small capacity** — at most `floor(W / w)` items of weight
  `w` can be taken, so only that many highest values per weight are kept.
- **Pareto frontier** — the list of (weight, value) pairs no other pair
  beats, merged item by item (heaviest first, so the shifted frontier
  stays short). Tried first when it plausibly beats the alternatives,
  with a size cap that falls back to the cheapest guaranteed method if
  the frontier grows too large.
- **DP over capacities** — `O(n * W)`, list-comprehension transitions.
- **DP over values** — `O(n * total value)` for the lightest weight per
  value; when many items share few distinct values, a grouped transition
  uses divide and conquer on the monotone argmin (the prefix sums of the
  sorted weights are convex).
- **Meet in the middle** — `O(2^(n/2))` for small n, pairing each left
  subset with the best right subset that still fits (exact fills count).

Items heavier than the capacity or worth 0 are dropped before solving,
and parsing is a single `map(int, data.split())` over the input bytes.

## Tests

`python3 test_solver.py` checks the solver and each method against
brute force on hundreds of random small cases across the bound shapes.
