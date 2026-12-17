#!/usr/bin/env python3
"""
Futoshiki Blitz: Fastest Inequality Grid Solver

Reads a batch of Futoshiki puzzles and writes the (unique) solution of each.

Grading mode:
    stdin is closed and stdout is ignored. Every ``/input/<id>.in`` file is
    read and the solved grids are written to ``/output/<id>.out``.

Local mode:
    When no ``/input/*.in`` files exist, puzzles are read from stdin and the
    solutions are written to stdout (handy for the sample).

Input format:
    Line 1: T                         (1 <= T <= 32 puzzles)
    Per puzzle:
        N K                           (4 <= N <= 8, K inequality constraints)
        N lines: the grid, space-separated, 0 = empty, otherwise 1..N
        K lines: r1 c1 r2 c2          meaning grid[r1][c1] < grid[r2][c2]
    Rows and columns must each contain 1..N exactly once.
    Every puzzle has a unique solution.

Output format:
    For each puzzle, N lines of space-separated values (the solved grid),
    puzzles back to back with no separator lines.

Why plain backtracking is not enough
------------------------------------
A naive cell-by-cell backtracker only learns about an inequality once both
of its cells are filled, and only learns about a row/column clash once the
clashing value is placed.  On a sparse 8x8 that means exploring an enormous
tree of partial Latin squares that were doomed from the start.

This solver instead keeps, for every cell, a *domain* of still-possible
values as a bitmask (bit v-1 set <=> value v is still possible) and runs
constraint propagation to a fixpoint before every branching decision:

1. Singleton elimination (all-different): a value fixed in a row/column is
   removed from every other cell of that row/column; two equal singletons
   in one unit are a contradiction.
2. Hidden singles (all-different): if some value can go in only one cell
   of a row/column, that cell is forced to that value; a value with no
   home in a unit is a contradiction.  (Computed for all values at once
   with the once/twice bit trick.)
3. Naked pairs/triples (all-different): k cells of a unit whose domains
   union to exactly k values reserve those values, so they are removed
   from the remaining cells of the unit.
4. Inequality bounds propagation (arc consistency for ``a < b``):
   a value v in a's domain has a support in b iff v < max(b), and a value
   w in b's domain has a support in a iff w > min(a).  So we delete every
   value >= max(b) from a and every value <= min(a) from b.  Because this
   is iterated to a fixpoint, bounds travel *through empty cells* and along
   whole inequality chains: in a < b < c < d, a is immediately capped at
   N-3, d floored at 4, and so on, long before any of them is filled.

Propagation is queue-driven: a row/column is only re-examined when one of
its cells changed, and an inequality only when one of its two cells
changed.  Since a parent node is already at a fixpoint, a child node only
has to propagate the cascade from its single branching assignment instead
of rescanning the whole grid.

Search then branches on the unfilled cell with the smallest domain
(minimum-remaining-values, ties broken by the number of still-unfilled
inequality neighbours), copying the 64-int domain list per node.  Branching
is binary -- "cell = v" versus "cell != v", largest v first (fail-first:
the largest surviving value is the one most squeezed by inequality upper
bounds) -- so a failed assignment is immediately learned as an exclusion
that propagation can exploit, instead of being rediscovered for every
sibling value.  Propagation does almost all of the work, so the search
tree stays tiny even on sparse 8x8 puzzles, comfortably inside a 1.9 s
per-test budget for a batch of up to 32 puzzles.
"""

import os
import sys
from glob import glob

# --------------------------------------------------------------------------
# Solver
# --------------------------------------------------------------------------


class _Puzzle:
    """Precomputed constraint structure for one puzzle size / inequality set."""

    __slots__ = ("n", "full", "units", "ineqs", "cell_ineqs")

    def __init__(self, n, ineqs_rc):
        self.n = n
        self.full = (1 << n) - 1
        units = []
        for r in range(n):
            units.append(tuple(r * n + c for c in range(n)))
        for c in range(n):
            units.append(tuple(r * n + c for r in range(n)))
        self.units = units
        self.ineqs = [(r1 * n + c1, r2 * n + c2) for (r1, c1, r2, c2) in ineqs_rc]
        self.cell_ineqs = [[] for _ in range(n * n)]
        for ei, (a, b) in enumerate(self.ineqs):
            self.cell_ineqs[a].append(ei)
            self.cell_ineqs[b].append(ei)


def _process_unit(dom, unit, full, changed_cells):
    """Apply all-different rules to one row/column until it is stable.

    Appends every cell whose domain shrank to ``changed_cells``.
    Returns False on contradiction.
    """
    while True:
        changed = False

        # Singleton elimination.
        used = 0
        for i in unit:
            d = dom[i]
            if d == 0:
                return False
            if d & (d - 1) == 0:  # singleton
                if used & d:
                    return False  # duplicate fixed value in unit
                used |= d
        if used:
            not_used = full & ~used
            for i in unit:
                d = dom[i]
                if d & (d - 1):  # not a singleton
                    nd = d & not_used
                    if nd == 0:
                        return False
                    if nd != d:
                        dom[i] = nd
                        changed = True
                        changed_cells.append(i)

        # Hidden singles via the once/twice bit trick: a value whose bit
        # ends up in `once` but not `twice` has exactly one home cell.
        once = 0
        twice = 0
        for i in unit:
            d = dom[i]
            twice |= once & d
            once |= d
        if once != full:
            return False  # some value has nowhere to go in this unit
        hidden = once & ~twice & ~used
        while hidden:
            bit = hidden & -hidden
            hidden ^= bit
            for i in unit:
                if dom[i] & bit:
                    if dom[i] != bit:
                        dom[i] = bit
                        changed = True
                        changed_cells.append(i)
                    break

        # Naked pairs / triples: k cells whose domains cover exactly
        # k values reserve those values within the unit.
        small = [i for i in unit if 1 < dom[i].bit_count() <= 3]
        if len(small) >= 2:
            for a_idx in range(len(small)):
                ia = small[a_idx]
                da = dom[ia]
                for b_idx in range(a_idx + 1, len(small)):
                    ib = small[b_idx]
                    union = da | dom[ib]
                    uc = union.bit_count()
                    if uc == 2:
                        keep = full & ~union
                        for i in unit:
                            if i != ia and i != ib:
                                d = dom[i]
                                if d & (d - 1):
                                    nd = d & keep
                                    if nd == 0:
                                        return False
                                    if nd != d:
                                        dom[i] = nd
                                        changed = True
                                        changed_cells.append(i)
                    if uc <= 3:
                        for c_idx in range(b_idx + 1, len(small)):
                            ic = small[c_idx]
                            union3 = union | dom[ic]
                            if union3.bit_count() == 3:
                                keep = full & ~union3
                                for i in unit:
                                    if i != ia and i != ib and i != ic:
                                        d = dom[i]
                                        if d & (d - 1):
                                            nd = d & keep
                                            if nd == 0:
                                                return False
                                            if nd != d:
                                                dom[i] = nd
                                                changed = True
                                                changed_cells.append(i)

        if not changed:
            return True


def _propagate(dom, pz, seed_cells):
    """Propagate to a fixpoint, mutating ``dom`` in place.

    ``seed_cells`` are the cells that changed since the last fixpoint
    (``None`` = everything, for the root).  Only units/inequalities touched
    by a changed cell are re-examined.  Returns False on contradiction.
    """
    n = pz.n
    full = pz.full
    units = pz.units
    ineqs = pz.ineqs
    cell_ineqs = pz.cell_ineqs

    unit_stack = []
    unit_inq = bytearray(2 * n)
    ineq_stack = []
    ineq_inq = bytearray(len(ineqs))

    def enqueue_cell(i, skip_unit=-1, skip_ineq=-1):
        r, c = divmod(i, n)
        if r != skip_unit and not unit_inq[r]:
            unit_inq[r] = 1
            unit_stack.append(r)
        cu = n + c
        if cu != skip_unit and not unit_inq[cu]:
            unit_inq[cu] = 1
            unit_stack.append(cu)
        for ei in cell_ineqs[i]:
            if ei != skip_ineq and not ineq_inq[ei]:
                ineq_inq[ei] = 1
                ineq_stack.append(ei)

    if seed_cells is None:
        for u in range(2 * n):
            unit_inq[u] = 1
            unit_stack.append(u)
        for ei in range(len(ineqs)):
            ineq_inq[ei] = 1
            ineq_stack.append(ei)
    else:
        for i in seed_cells:
            enqueue_cell(i)

    while unit_stack or ineq_stack:
        # Inequality bounds first: cheap, and the tightened bounds make
        # the unit rules below stronger.
        while ineq_stack:
            ei = ineq_stack.pop()
            ineq_inq[ei] = 0
            a, b = ineqs[ei]
            da = dom[a]
            db = dom[b]
            if da == 0 or db == 0:
                return False
            max_b = db.bit_length() - 1          # largest value index in b
            min_a = (da & -da).bit_length() - 1  # smallest value index in a
            # a must stay below some value of b: keep only bits < max_b.
            na = da & ((1 << max_b) - 1) if max_b else 0
            if na == 0:
                return False
            # b must stay above some value of a: keep only bits > min_a.
            nb = db & (full ^ ((1 << (min_a + 1)) - 1))
            if nb == 0:
                return False
            if na != da:
                dom[a] = na
                enqueue_cell(a, skip_ineq=ei)
            if nb != db:
                dom[b] = nb
                enqueue_cell(b, skip_ineq=ei)

        while unit_stack:
            u = unit_stack.pop()
            unit_inq[u] = 0
            changed_cells = []
            if not _process_unit(dom, units[u], full, changed_cells):
                return False
            for i in changed_cells:
                enqueue_cell(i, skip_unit=u)
            if ineq_stack:
                break  # go tighten bounds before more unit work

    return True


def _search(dom, pz, seed_cells):
    """MRV binary-branching search with propagation at every node.

    Returns a solved domain list (all singletons) or None.
    """
    if not _propagate(dom, pz, seed_cells):
        return None

    # Pick the unfilled cell with the smallest domain (MRV); break ties by
    # the number of still-unfilled inequality neighbours, so the cell most
    # entangled with the inequality graph goes first.
    best_size = pz.n + 1
    for d in dom:
        size = d.bit_count()
        if 1 < size < best_size:
            best_size = size
    if best_size == pz.n + 1:
        return dom  # every cell is a singleton: solved

    best = -1
    best_neighbours = -1
    for i, d in enumerate(dom):
        if d.bit_count() != best_size:
            continue
        neighbours = 0
        for ei in pz.cell_ineqs[i]:
            a, b = pz.ineqs[ei]
            other = b if a == i else a
            if dom[other].bit_count() > 1:
                neighbours += 1
        if neighbours > best_neighbours:
            best = i
            best_neighbours = neighbours

    # Binary branching on the largest surviving value: assign it, or learn
    # its exclusion.  The exclusion branch reuses all propagation work
    # instead of re-deriving it per sibling value.
    bit = 1 << (dom[best].bit_length() - 1)
    child = dom[:]
    child[best] = bit
    solved = _search(child, pz, (best,))
    if solved is not None:
        return solved
    child = dom[:]
    child[best] &= ~bit
    if child[best] == 0:
        return None
    return _search(child, pz, (best,))


def solve_one(n, grid, ineqs_rc):
    """Solve one puzzle. ``grid`` is a flat list of n*n ints (0 = empty),
    ``ineqs_rc`` a list of (r1, c1, r2, c2) with grid[r1][c1] < grid[r2][c2].
    Returns a flat list of n*n solved values."""
    # Binary branching depth is bounded by total domain values (<= 64*7).
    sys.setrecursionlimit(10000)
    pz = _Puzzle(n, ineqs_rc)
    dom = [pz.full] * (n * n)
    for i, v in enumerate(grid):
        if v:
            dom[i] = 1 << (v - 1)
    solved = _search(dom, pz, None)
    if solved is None:
        raise ValueError("puzzle has no solution")
    # Singleton bit (1 << (v-1)) -> value v.
    return [d.bit_length() for d in solved]


# --------------------------------------------------------------------------
# Parsing / formatting
# --------------------------------------------------------------------------


def solve_text(text):
    """Solve a whole batch given as text; return the output text."""
    nums = list(map(int, text.split()))
    if not nums:
        return ""
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        grid = nums[pos:pos + n * n]
        pos += n * n
        ineqs = []
        for _ in range(k):
            ineqs.append(tuple(nums[pos:pos + 4]))
            pos += 4
        solved = solve_one(n, grid, ineqs)
        for r in range(n):
            out_lines.append(
                " ".join(str(solved[r * n + c]) for c in range(n))
            )
    return "\n".join(out_lines) + ("\n" if out_lines else "")


# --------------------------------------------------------------------------
# Entry point
# --------------------------------------------------------------------------


def main():
    input_files = sorted(glob("/input/*.in"))
    if input_files:
        # Grading mode: stdin closed, stdout ignored.
        os.makedirs("/output", exist_ok=True)
        for path in input_files:
            with open(path, "r") as fh:
                result = solve_text(fh.read())
            base = os.path.basename(path)
            out_name = base[:-3] + ".out" if base.endswith(".in") else base + ".out"
            with open(os.path.join("/output", out_name), "w") as fh:
                fh.write(result)
    else:
        # Local mode: stdin -> stdout.
        data = sys.stdin.read()
        if data.strip():
            sys.stdout.write(solve_text(data))


if __name__ == "__main__":
    main()
