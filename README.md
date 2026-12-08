# knapsack-blitz

[![board status](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![current rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/nmlyz/knapsack-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard)
[![reward pool](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/nmlyz/knapsack-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

An exact 0/1 knapsack solver for batches of instances, in one Python
program using only the standard library. Each case asks for the largest
total value of a set of items, each taken at most once, whose total
weight stays within the capacity.

## Running

```sh
python3 main.py
```

The program reads the batch file in `/input` (or in the directory named
by `MAKEFUN_INPUT_DIR`): a first number T, then for each case N and the
capacity W, then N weight/value pairs. It writes one maximum total
value per case, in order, to the matching `.out` file in `/output` (or
`MAKEFUN_OUTPUT_DIR`).

## Method

The solver picks a method per case by estimated work: a direct sum when
every usable item fits; a dynamic program over capacities or over
values with the whole table packed into one big integer, so each item
is a constant number of big-integer operations; branch and bound with a
fractional-knapsack bound when item densities differ enough for the
bound to prune; and meet in the middle over integer-encoded subset
sums otherwise. Every answer is the exact optimum.
