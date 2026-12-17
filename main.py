# SPDX-License-Identifier: MIT
"""Futoshiki Blitz solver.

Reads the batch from /input/<id>.in and writes solved grids to
/output/<id>.out (grading mode). When no input file is present it falls
back to stdin -> stdout, which is how the public sample is checked by hand.

Method: bitmask candidate domains per cell (bit v-1 set <=> value v is
still possible) with worklist propagation to a fixpoint of
  * inequality arc consistency: for a < b, a keeps only values below
    max(b) and b only values above min(a), so bounds travel through
    chains of empty cells;
  * naked singles: a fixed value is removed from its row/column peers;
  * hidden singles: a value that fits in only one cell of a row/column
    is fixed there.
Search branches on the cell minimising domain-size / weighted-degree
(dom/wdeg: constraint weights grow whenever propagation fails on them, so
the search learns which rows, columns and inequalities are hard), tries
values in the direction the cell's inequalities suggest, and restarts
with randomised value order under a growing node budget if a puzzle
turns out to have a heavy-tailed search tree (weights persist across
restarts).
"""
import os
import sys

POP = [i.bit_count() for i in range(256)]          # popcount of a domain mask
MAXV = [i.bit_length() for i in range(256)]        # largest value in mask
MINV = [(i & -i).bit_length() for i in range(256)]  # smallest value in mask
BELOW = [0] + [(1 << (m - 1)) - 1 for m in range(1, 10)]  # BELOW[m]: values < m

_cache = {}


class _Restart(Exception):
    pass


def _units(n):
    """Rows and columns as tuples of cell indices, the full domain mask,
    ABOVE[m] = mask of values > m, and each cell's (row, column) unit ids.
    Cached per board size."""
    hit = _cache.get(n)
    if hit is None:
        units = []
        for r in range(n):
            base = r * n
            units.append(tuple(base + c for c in range(n)))
        for c in range(n):
            units.append(tuple(r * n + c for r in range(n)))
        full = (1 << n) - 1
        above = [full ^ ((1 << m) - 1) for m in range(10)]
        cell_units = [(i // n, n + i % n) for i in range(n * n)]
        hit = (units, full, above, cell_units)
        _cache[n] = hit
    return hit


def solve(n, givens, ineqs):
    """givens: list of n*n ints (0 = empty). ineqs: list of (a, b) cell
    index pairs meaning value[a] < value[b]. Returns list of n*n values."""
    units, full, above, cell_units = _units(n)
    below = BELOW
    pop = POP
    m = n * n
    dom = [full if g == 0 else 1 << (g - 1) for g in givens]
    deg = [0] * m
    bias = [0] * m  # >0: cell tends small (is the "<" side), <0: tends large
    nu = len(units)
    nk = len(ineqs)
    # trig[i]: encoded constraints to re-check when cell i's domain shrinks.
    # Unit ui is encoded as ui, inequality j as nu + j.
    trig = [list(cell_units[i]) for i in range(m)]
    seed = 0x9E3779B97F4A7C15 ^ (sum(givens) * 1000003 + nk * 9176 + n)
    for j, (a, b) in enumerate(ineqs):
        deg[a] += 1
        deg[b] += 1
        bias[a] += 1
        bias[b] -= 1
        trig[a].append(nu + j)
        trig[b].append(nu + j)
    wdeg = [2 + deg[i] for i in range(m)]  # weighted degree, grows on failure
    ncon = nu + nk
    nodes = [0]
    budget = [192]
    randomized = [False]
    rng = [seed or 0x2545F4914F6CDD1D]

    def propagate(dom, seed_cell):
        # seed_cell: the cell whose domain just shrank, or -1 at the root
        # (check every constraint). Only constraints touched by a change
        # are re-queued, and a unit is not re-queued for its own naked-
        # single removals unless a new singleton appeared, since it is
        # otherwise already stable with respect to itself.
        flags = bytearray(ncon)
        if seed_cell < 0:
            q = list(range(ncon))
            flags[:] = b"\x01" * ncon
        else:
            q = list(trig[seed_cell])
            for t in q:
                flags[t] = 1
        push = q.append
        while q:
            t = q.pop()
            flags[t] = 0
            if t >= nu:
                a, b = ineqs[t - nu]
                da = dom[a]
                db = dom[b]
                nda = da & below[MAXV[db]]
                if nda != da:
                    if not nda:
                        wdeg[a] += 1
                        wdeg[b] += 1
                        return False
                    dom[a] = nda
                    da = nda
                    for tt in trig[a]:
                        if tt != t and not flags[tt]:
                            flags[tt] = 1
                            push(tt)
                ndb = db & above[MINV[da]]
                if ndb != db:
                    if not ndb:
                        wdeg[a] += 1
                        wdeg[b] += 1
                        return False
                    dom[b] = ndb
                    for tt in trig[b]:
                        if not flags[tt]:
                            flags[tt] = 1
                            push(tt)
            else:
                unit = units[t]
                sing = once = twice = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                    if not d & (d - 1):
                        if sing & d:
                            for i2 in unit:
                                wdeg[i2] += 1
                            return False
                        sing |= d
                if once != full:
                    for i2 in unit:
                        wdeg[i2] += 1
                    return False
                if sing:
                    ns = ~sing
                    for i in unit:
                        d = dom[i]
                        if d & (d - 1) and d & sing:
                            nd = d & ns
                            if not nd:
                                for i2 in unit:
                                    wdeg[i2] += 1
                                return False
                            dom[i] = nd
                            if nd & (nd - 1):
                                for tt in trig[i]:
                                    if tt != t and not flags[tt]:
                                        flags[tt] = 1
                                        push(tt)
                            else:
                                for tt in trig[i]:
                                    if not flags[tt]:
                                        flags[tt] = 1
                                        push(tt)
                hidden = once & ~twice & ~sing
                while hidden:
                    bit = hidden & -hidden
                    hidden ^= bit
                    for i in unit:
                        if dom[i] & bit:
                            if dom[i] != bit:
                                dom[i] = bit
                                for tt in trig[i]:
                                    if not flags[tt]:
                                        flags[tt] = 1
                                        push(tt)
                            break
                    else:
                        for i2 in unit:
                            wdeg[i2] += 1
                        return False
        return True

    def search(dom, seed_cell):
        nodes[0] += 1
        if nodes[0] > budget[0]:
            raise _Restart
        if not propagate(dom, seed_cell):
            return None
        best = -1
        bestpop = 9
        bestw = 1
        for i, d in enumerate(dom):
            if d & (d - 1):
                p = pop[d]
                w = wdeg[i]
                if best < 0 or p * bestw < bestpop * w:
                    best = i
                    bestpop = p
                    bestw = w
        if best < 0:
            return dom
        d = dom[best]
        if randomized[0]:
            bits = []
            while d:
                bit = d & -d
                d ^= bit
                bits.append(bit)
            x = rng[0]  # xorshift64 Fisher-Yates shuffle
            for i in range(len(bits) - 1, 0, -1):
                x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF
                x ^= x >> 7
                x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF
                j = x % (i + 1)
                bits[i], bits[j] = bits[j], bits[i]
            rng[0] = x
            for bit in bits:
                nd = dom.copy()
                nd[best] = bit
                r = search(nd, best)
                if r is not None:
                    return r
            return None
        if bias[best] < 0:
            while d:
                bit = 1 << (d.bit_length() - 1)
                d ^= bit
                nd = dom.copy()
                nd[best] = bit
                r = search(nd, best)
                if r is not None:
                    return r
            return None
        while d:
            bit = d & -d
            d ^= bit
            nd = dom.copy()
            nd[best] = bit
            r = search(nd, best)
            if r is not None:
                return r
        return None

    while True:
        try:
            sol = search(dom.copy(), -1)
            break
        except _Restart:
            nodes[0] = 0
            budget[0] = int(budget[0] * 1.6) + 64
            randomized[0] = True
    return [d.bit_length() for d in sol]


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out_lines = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        givens = nums[pos:pos + m]
        pos += m
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos], nums[pos + 1], nums[pos + 2], nums[pos + 3]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        vals = solve(n, givens, ineqs)
        for r in range(n):
            out_lines.append(" ".join(map(str, vals[r * n:(r + 1) * n])))
    return "\n".join(out_lines) + "\n"


def main():
    in_dir = os.environ.get("FUTOSHIKI_IN", "/input")
    out_dir = os.environ.get("FUTOSHIKI_OUT", "/output")
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
        result = run(data)
        try:
            os.makedirs(out_dir, exist_ok=True)
        except OSError:
            pass
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
            f.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.write(run(data))


if __name__ == "__main__":
    main()
