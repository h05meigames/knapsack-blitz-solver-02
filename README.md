# 0/1 Knapsack Blitz — Fastest Exact Solver v2

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/h05meigames/knapsack-blitz-solver-02/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/h05meigames/knapsack-blitz-solver-02/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

An exact 0/1 knapsack solver in Python 3.13 (stdlib only), written for the
make.fun bounty [0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).
Version 2 of our entry: same exact answers as v1, far less CPU time
(about 25x faster than v1 on the public practice set, measured locally).

## How it works

`main.py` reads the batch from `/input/<id>.in` and writes one maximum total
value per case to `/output/<id>.out` (file I/O, not stdin/stdout).

Each case is solved exactly, in this pipeline:

1. Drop unusable items (weight above capacity) and zero-value items;
   a zero-weight item with positive value is always taken.
2. If all usable items fit, the answer is their total value.
3. **Core reduction.** Items are sorted by value density; a greedy
   solution gives a lower bound and the fractional (LP) relaxation an
   upper bound, both in exact integer arithmetic. Every item whose
   in/out status is forced by those bounds is fixed (cheap sufficient
   tests first, exact LP-bound tests only for the undecided items
   near the break item). What is left is a small core around the
   break item — usually a handful of items out of hundreds.
4. The core is solved with the cheapest exact engine for its shape:
   **SWAR packed big-int DP** over capacity or over value (a whole DP
   table in one integer, one big-int operation per lane-wise update),
   list DP, meet in the middle with Pareto pruning and packed-int
   subsets, or a Pareto-frontier DP as a last resort. The choice is
   made from calibrated cost estimates; a wrong pick costs time,
   never correctness.

One rule this solver deliberately does *not* use: deleting an item
because another item "dominates" it. That rule is valid for unbounded
knapsack but false for 0/1 — two items can both belong to the optimum
even when one dominates the other (e.g. items (5,1) and (10,1) with
capacity 15 have optimum 2, not 1). Item fixings here come only from
the LP-bound tests, which are proven sound in the code comments.

No sleeps, no busy-waiting, deterministic output, no network.

Local check:

```sh
python3 main.py <input.in> <output.out>
```

## Referral

https://make.fun/r/0ene8b3q

## License

MIT — see [LICENSE](LICENSE).
