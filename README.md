# Futoshiki Blitz: Fastest Inequality Grid Solver

[ ![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg) ](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rizalarkana77/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/rizalarkana77/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/reward.svg)

A fast Futoshiki solver built for the
[make.fun](https://make.fun) competition
**"Futoshiki Blitz: Fastest Inequality Grid Solver"**
(`u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989`).
It solves batches of Futoshiki puzzles — Latin-square grids with
inequality constraints between cells — using bitmask candidate domains,
arc-consistency-style inequality bounds propagation that carries bounds
through empty cells, all-different propagation (singleton elimination,
hidden singles, naked pairs/triples), and minimum-remaining-values binary
branching. No dependencies beyond the Python 3 standard library.

## The problem

Futoshiki is played on an `N x N` grid. Every row and every column must
contain the values `1..N` exactly once (a Latin square). Some cells are
given, and some pairs of cells carry an inequality constraint
`grid[r1][c1] < grid[r2][c2]`. Each puzzle has a unique solution; find it.

Sizes range from `4 <= N <= 8`, a batch holds `1 <= T <= 32` puzzles, and
the time limit is 1.9 seconds per test. That budget is the whole point of
the competition: a plain backtracker that fills cells one by one and only
checks an inequality once both of its cells are filled will thrash on a
sparse 8x8, exploring huge numbers of partial Latin squares that were
doomed from the start. The solver has to *propagate* — derive, before
guessing, everything the constraints already imply about cells that are
still empty.

## Input / output format

Grading mode: stdin is closed and stdout is ignored. The program reads
every `/input/<id>.in` file and writes the solved grids to the matching
`/output/<id>.out` file (creating `/output` if needed).

Local mode: when no `/input/*.in` files exist, the program reads the batch
from stdin and writes the solutions to stdout, which makes it easy to run
the sample by hand.

Input format:

```
T                       number of puzzles (1..32)
N K                     grid size (4..8) and number of inequalities
<N lines>               the grid, space-separated, 0 = empty
<K lines>               r1 c1 r2 c2   meaning grid[r1][c1] < grid[r2][c2]
... repeated T times
```

Output format: for each puzzle, `N` lines of space-separated values — the
solved grid — with puzzles written back to back and no separator lines.

### Sample

Input:

```
1
4 6
0 0 0 0
3 0 0 0
4 0 0 0
0 0 0 0
0 0 0 1
0 1 0 2
0 2 0 3
1 2 1 3
2 3 2 2
3 1 3 0
```

Output:

```
1 2 3 4
3 4 1 2
4 3 2 1
2 1 4 3
```

The top row is forced into `1 < 2 < 3 < 4` by the first three
inequalities alone — a small taste of why bounds propagation matters:
no cell of that row is given, yet the whole row is already determined
before search even starts.

## Algorithm

### Candidate domains as bitmasks

Every cell carries a *domain*: the set of values it can still take,
stored as a bitmask in a plain Python `int` (bit `v-1` set means value
`v` is still possible). The whole grid state is a list of at most 64
small ints, so copying the state for a search node is one cheap list
slice, and domain operations are single machine-word bit operations:
size is `int.bit_count()`, minimum is the lowest set bit, maximum is
`int.bit_length() - 1`.

### Propagation to a fixpoint

Before every branching decision, four rules are applied repeatedly until
none of them can shrink any domain further:

1. **Singleton elimination (all-different).** A value fixed in a row or
   column is removed from every other cell of that row/column. Two equal
   singletons in one unit are an immediate contradiction.
2. **Hidden singles (all-different).** If some value can go in only one
   cell of a row/column, that cell is forced to that value; a value with
   no home in a unit is a contradiction. All values are checked at once
   with the once/twice bit trick (`twice |= once & d; once |= d` over the
   unit's domains; bits in `once & ~twice` have exactly one home). This
   rule turns out to be essential: disabling the all-different rules
   beyond singleton elimination makes the hard test puzzle below
   explode from hundreds of search nodes to ~185,000.
3. **Naked pairs and triples (all-different).** If `k` cells of a unit
   have domains whose union is exactly `k` values, those values are
   reserved for those cells and are removed from the rest of the unit.
4. **Inequality bounds propagation (arc consistency for `a < b`).**
   A value `v` in `a`'s domain has a supporting value in `b` if and only
   if `v < max(b)`; a value `w` in `b`'s domain has a support in `a` if
   and only if `w > min(a)`. So every value `>= max(b)` is deleted from
   `a`, and every value `<= min(a)` is deleted from `b`. Iterated to a
   fixpoint, bounds travel *through empty cells* and along whole
   inequality chains: in `a < b < c < d` on an 8x8, `a` is immediately
   capped at 5, `b` squeezed into `2..6`, `c` into `3..7`, and `d`
   floored at 4 — long before any of them is filled. This is exactly
   the inference a plain backtracker misses.

### Queue-driven, incremental propagation

Propagation is driven by a work queue: a row/column is re-examined only
when one of its cells changed, and an inequality only when one of its
two cells changed. Since a parent search node is already at a fixpoint,
a child node only propagates the cascade from its single branching
assignment instead of rescanning the whole grid. Unit processing itself
loops internally until that unit is stable, so newly forced singletons
immediately eliminate their value from the rest of the unit.

### Search: MRV + binary branching

If propagation does not finish the puzzle, search branches on the
unfilled cell with the smallest domain (minimum-remaining-values),
breaking ties by the number of still-unfilled inequality neighbours —
the cell most entangled with the inequality graph goes first.

Branching is binary: `cell = v` versus `cell != v`, trying the largest
surviving value first (fail-first: the largest value is the one most
squeezed by inequality upper bounds). The exclusion branch is the key
advantage over naive multi-way branching — when an assignment fails,
the learned exclusion `cell != v` is handed straight back to
propagation, which can exploit it everywhere, instead of the search
rediscovering the same dead end under every sibling value.

## Performance

Measured locally (Python 3.12, single core) on deliberately nasty
puzzles: random 8x8 Latin squares reduced to *minimal* unique puzzles
by greedily deleting givens and inequalities while the solution stayed
unique (verified by exhaustive solution counting). The resulting
puzzles have as few as 2–4 givens and ~32–39 inequalities, and removing
any single remaining clue makes the solution non-unique.

One such puzzle (4 givens, 34 inequalities, unique solution):

```
1
8 34
0 0 0 0 0 0 0 0
0 0 0 0 0 0 0 0
0 0 0 7 0 0 0 0
0 0 0 0 0 0 0 0
3 0 0 0 0 0 0 0
0 0 5 0 0 0 0 0
0 0 0 0 4 0 0 0
0 0 0 0 0 0 0 0
0 0 0 1
0 1 1 1
0 3 0 4
0 5 1 5
1 0 1 1
1 1 1 2
1 3 1 2
1 5 1 4
1 6 1 5
1 6 1 7
3 0 2 0
2 2 3 2
2 5 2 6
2 5 3 5
3 1 4 1
3 3 4 3
3 5 3 6
3 6 3 7
4 2 4 1
4 4 4 3
5 4 4 4
4 7 4 6
5 1 5 0
5 5 5 6
5 7 6 7
7 1 6 1
6 3 6 2
7 3 6 3
6 4 7 4
7 5 6 5
7 6 6 6
6 7 7 7
7 0 7 1
7 1 7 2
```

solves to

```
4 5 2 3 7 1 8 6
6 7 8 5 3 2 1 4
8 2 1 7 6 3 4 5
5 1 3 4 2 6 7 8
3 8 4 6 5 7 2 1
7 3 5 8 1 4 6 2
1 6 7 2 4 8 5 3
2 4 6 1 8 5 3 7
```

Timings:

| Test | Time |
| --- | --- |
| Sample (4x4) | instant |
| One minimal unique 8x8 (above), whole process incl. startup | ~0.08 s |
| Batch of 32 copies of that same minimal 8x8 (`T = 32`) | ~1.13 s |
| 7 different minimal unique 8x8 puzzles, solver time total / worst | ~0.13 s / ~0.04 s |
| 60 random puzzles, `N = 4..8`, validity-checked | ~0.26 s total |

So even a worst-case batch of 32 maximally-minimal 8x8 puzzles fits
inside the 1.9 s per-test limit, and realistic competition puzzles —
which are not adversarially clue-minimized — solve in a few
milliseconds each.

## Usage

Grading (make.fun) mode — reads `/input/*.in`, writes `/output/*.out`:

```
python3 main.py
```

Local mode — no `/input/*.in` files present, stdin to stdout:

```
python3 main.py < sample.in
```

## Repository layout

- `main.py` — the complete solver (standard library only), with the
  algorithm documented in its module docstring.
- `README.md` — this file.
- `LICENSE` — MIT license.

## License

MIT — see [LICENSE](LICENSE).
