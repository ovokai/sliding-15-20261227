# Sliding 15-Puzzle Blitz: Fastest Solver

[![make.fun competition](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/ovokai/sliding-15-20261227/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/ovokai/sliding-15-20261227/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

Optimal 15-puzzle solver in pure-stdlib Python. Reads boards (16 integers
each, back to back) from stdin and prints the minimum number of
single-tile slides for each board.

## Method

IDA* guided by additive (disjoint) pattern databases, prebuilt offline
and stored in this repo as compact assets (~13.3 MB total):

- Four 6-6-3 tile partitions: two partition geometries, each also used
  under board transposition (which fixes the blank's goal cell, so the
  transposed partitions reuse the same tables). The heuristic is the
  max of the four partition sums.
- Each 6-tile group table holds exact additive PDB values (blank
  included; a move costs 1 only when a pattern tile slides), stored as
  one base byte per tile configuration (minimum over blank positions)
  plus a bitplane marking blank slots worth base + 2, zlib-compressed.
- Per move only the group containing the moved tile (one per partition)
  is re-evaluated, via packed positions and split rank-lookup tables.
- Move ordering plus a per-iteration transposition table.

Configurations compared on the practice files included 5-5-5 and
single/dual/triple 6-6-3 partitions (with and without transposition
partitions); the shipped four-partition setup expanded the fewest nodes
per second of wall time (117,942 nodes on p5-longest).

## Measured practice times

End-to-end wall time per file (Python start + table loading + search,
local Python 3.12; outputs match the reference exactly on every file):

| file | time |
| --- | --- |
| ex1-brief | 0.26 s |
| ex2-near | 0.28 s |
| p1-practice | 0.66 s |
| p2-practice | 0.66 s |
| p3-practice | 0.72 s |
| p4-practice | 0.92 s |
| p5-longest | 0.97 s |
