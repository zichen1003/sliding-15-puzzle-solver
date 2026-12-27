# Sliding 15-Puzzle Blitz: Fastest Solver

![make.fun](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg) ![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/zichen1003/sliding-15-puzzle-solver/rank.svg) ![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/zichen1003/sliding-15-puzzle-solver/reward.svg)

Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012): given a file of 4x4 sliding puzzles, print for each board the fewest moves that solve it, as fast as possible.

## Algorithm

Exact A* search (so every answer is proven optimal by the search itself) with an admissible heuristic that is the maximum of three lower bounds:

- **Additive pattern databases, blank included.** The 15 tiles are split into three disjoint groups of five. For each group a precomputed table gives, for the positions of the blank and that group's tiles, the fewest moves of that group's tiles needed to bring them home (blank moves through other tiles cost 0). The groups are disjoint, so the three values add up to a lower bound on the total number of moves.
- **Additive pattern databases, blank-free, second partition.** Same idea for a different grouping of the tiles, with tables that ignore the blank position. Weaker per group, but a different partition, so taking the maximum helps.
- **Walking distance.** Row and column components: from how many tiles in each row belong to each goal row (and the blank's row), the fewest vertical moves; likewise horizontally. Their sum bounds the total.

Board state, pattern-database codes, and walking-distance codes are all packed into integers and updated incrementally per move; table lookups for a component are skipped when an upper bound (parent value + 1) shows it cannot raise the heuristic, and filled in only if the node is actually expanded.

## Tables

`tables.txt` holds the precomputed tables as base64 text: lzma-compressed, nibble-packed delta tables. Each pattern-database entry stores `(value - group Manhattan distance) / 2`, a small non-negative integer (value and Manhattan distance have the same parity), indexed directly by the packed position code. The walking-distance table (24,964 arrangements) is stored as packed 64-bit code/value pairs. Tables were built offline by 0-1 BFS / BFS over the abstract state spaces; `main.py` only reads and unpacks them.

## Layout

- `main.py` — the program (Python 3 standard library only). Reads `/input/<id>.in`, writes `/output/<id>.out`, one answer per board.
- `tables.txt` — precomputed heuristic tables (base64 text).
- `LICENSE` — MIT.
