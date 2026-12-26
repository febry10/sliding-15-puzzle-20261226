# Sliding 15-Puzzle Blitz: Fastest Solver

[![make.fun bounty](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![make.fun](https://img.shields.io/badge/make.fun-bounty-blue)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![Python 3.13](https://img.shields.io/badge/python-3.13-blue)](https://www.python.org/)

Finds the minimum number of tile slides to solve 4x4 sliding 15-puzzle boards,
as fast as possible.

## Method

Exact A* search guided by additive (disjoint) pattern databases: three
precomputed 5-5-5 pattern tables (tiles {1..5}, {6..10}, {11..15}), stored
compressed in the repository and unpacked once per run. The heuristic is
admissible, so every answer is proven optimal by the search itself.

## Run

`python3 -P -s main.py` — reads `/input/<id>.in`, writes `/output/<id>.out`
(one optimal move count per board).

## License

MIT
