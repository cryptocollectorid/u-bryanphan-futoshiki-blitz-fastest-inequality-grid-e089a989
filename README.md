# Futoshiki Blitz: Fastest Inequality Grid Solver

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/cryptocollectorid/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/cryptocollectorid/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

A fast pure-Python (3.13, standard library only) solver for batches of
Futoshiki puzzles: N×N Latin squares (4 ≤ N ≤ 8) with givens and
inequality clues `grid[r1][c1] < grid[r2][c2]`, up to 32 puzzles per batch.

## How it works

- **Bitmask domains**: each cell keeps a mask of candidate values.
- **Worklist propagation** to a fixpoint of inequality arc consistency
  (bounds travel through chains of empty cells), naked singles and
  hidden singles in every row and column. Only constraints touched by a
  domain change are re-checked.
- **dom/wdeg branching**: the search branches on the cell minimising
  domain-size / weighted-degree, where constraint weights grow whenever
  propagation fails on them, so the search learns which rows, columns
  and inequalities are hard. Values are tried in the direction the
  cell's inequalities suggest.
- **Restarts**: if a puzzle's search tree is heavy-tailed, the search
  restarts with randomised value order under a growing node budget,
  keeping the learned weights.

## Running

Grading mode reads the only `/input/<id>.in` file and writes
`/output/<id>.out`:

```sh
python3 -P -s main.py
```

For a local check it also falls back to stdin → stdout when no input
file is present:

```sh
printf '1\n4 6\n0 0 0 0\n3 0 0 0\n4 0 0 0\n0 0 0 0\n0 0 0 1\n0 1 0 2\n0 2 0 3\n1 2 1 3\n2 3 2 2\n3 1 3 0\n' | python3 main.py
# 1 2 3 4
# 3 4 1 2
# 4 3 2 1
# 2 1 4 3
```

Input format: line 1 is `T`; each puzzle is `N K`, then N lines of
givens (0 = empty), then K lines `r1 c1 r2 c2` (0-indexed) meaning
`grid[r1][c1] < grid[r2][c2]`. Output is N lines of space-separated
integers per puzzle, in input order.

## License

MIT — see [LICENSE](LICENSE).
