"""Futoshiki Blitz solver for the make.fun bounty of the same name.

Reads a batch of Futoshiki puzzles (T, then per puzzle "N K", the givens
grid and K inequalities "r1 c1 r2 c2" meaning grid[r1][c1] < grid[r2][c2])
from the single file in /input and writes the solved grids to the matching
file in /output.  With no /input file (local sample check) it reads stdin
and writes stdout instead.

Method, chosen by benchmarking variants on the public practice file and on
self-generated minimal-clue puzzles: each cell keeps a bitmask of its
possible values and a work queue propagates every shrinkage -- a settled
cell removes its value from its row and column, and each inequality trims
the smaller cell below the larger cell's maximum and the larger cell above
the smaller cell's minimum, so bounds travel through empty cells.  When
the queue settles, units (rows/columns) whose domains changed are scanned
for hidden singles and naked pairs; any deduction re-enters the queue.
Search branches on the cell with the fewest values left (ties broken by
inequality degree) and tries values least-constraining first, counting
both peer cells that would lose the value and inequality neighbours that
would lose values to the new bound.  Deterministic, standard library only,
no network, no clock, no randomness.
"""

import os
import sys

# Popcount for every domain mask (values 1..8 -> bits 0..7).
PC = [bin(i).count("1") for i in range(256)]
DIGITS = " 12345678"

# Per-size static structure, built once and reused across a batch:
# (cell count, full mask, peers, units, cell units, GT, LT) where
# GT[v] keeps values > v and LT[v] keeps values < v.
_STRUCTS = {}


def structs(n):
    got = _STRUCTS.get(n)
    if got is not None:
        return got
    m = n * n
    full = (1 << n) - 1
    peers = tuple(
        tuple([r * n + c2 for c2 in range(n) if c2 != c]
              + [r2 * n + c for r2 in range(n) if r2 != r])
        for r in range(n) for c in range(n))
    units = (tuple(tuple(r * n + c for c in range(n)) for r in range(n))
             + tuple(tuple(r * n + c for r in range(n)) for c in range(n)))
    cell_units = tuple((i // n, n + i % n) for i in range(m))
    gt = tuple(full << v & full for v in range(n + 1))
    lt = tuple([0] + [(1 << (v - 1)) - 1 for v in range(1, n + 1)])
    got = (m, full, peers, units, cell_units, gt, lt)
    _STRUCTS[n] = got
    return got


def solve(n, givens, ineqs):
    """Return the solved grid as a flat list of values 1..n."""
    m, full, peers, units, cell_units, GT, LT = structs(n)
    greater = [[] for _ in range(m)]   # greater[i]: cells that must exceed i
    smaller = [[] for _ in range(m)]   # smaller[i]: cells that must be below i
    for a, b in ineqs:
        greater[a].append(b)
        smaller[b].append(a)
    degree = [len(greater[i]) + len(smaller[i]) for i in range(m)]
    dom0 = [full] * m
    init = []
    for i, g in enumerate(givens):
        if g:
            dom0[i] = 1 << (g - 1)
            init.append(i)
    for a, b in ineqs:
        init.append(a)
        init.append(b)

    def propagate(dom, stack):
        pc = PC
        inq = bytearray(m)
        st = []
        for i in stack:
            if not inq[i]:
                inq[i] = 1
                st.append(i)
        dirty = bytearray(b"\x01" * (2 * n))
        while True:
            while st:
                i = st.pop()
                inq[i] = 0
                d = dom[i]
                if not d:
                    return False
                if d & (d - 1) == 0:
                    for p in peers[i]:
                        dp = dom[p]
                        if dp & d:
                            nd = dp ^ d
                            if not nd:
                                return False
                            dom[p] = nd
                            u, v = cell_units[p]
                            dirty[u] = 1
                            dirty[v] = 1
                            if not inq[p]:
                                inq[p] = 1
                                st.append(p)
                if greater[i]:
                    keep = GT[(d & -d).bit_length()]  # above i's minimum
                    for j in greater[i]:
                        dj = dom[j]
                        nd = dj & keep
                        if nd != dj:
                            if not nd:
                                return False
                            dom[j] = nd
                            u, v = cell_units[j]
                            dirty[u] = 1
                            dirty[v] = 1
                            if not inq[j]:
                                inq[j] = 1
                                st.append(j)
                if smaller[i]:
                    keep = LT[d.bit_length()]  # below i's maximum
                    for j in smaller[i]:
                        dj = dom[j]
                        nd = dj & keep
                        if nd != dj:
                            if not nd:
                                return False
                            dom[j] = nd
                            u, v = cell_units[j]
                            dirty[u] = 1
                            dirty[v] = 1
                            if not inq[j]:
                                inq[j] = 1
                                st.append(j)
            changed = False
            for ui, unit in enumerate(units):
                if not dirty[ui]:
                    continue
                dirty[ui] = 0
                once = 0
                twice = 0
                sing = 0
                pair_seen = 0
                pair_dup = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                    if d & (d - 1) == 0:
                        sing |= d
                    elif pc[d] == 2:
                        bit = 1 << d
                        if pair_seen & bit:
                            pair_dup |= bit
                        else:
                            pair_seen |= bit
                if once != full:
                    return False
                hidden = once & ~twice & ~sing
                while hidden:
                    b = hidden & -hidden
                    hidden ^= b
                    for i in unit:
                        if dom[i] & b:
                            dom[i] = b
                            changed = True
                            u, v = cell_units[i]
                            dirty[u] = 1
                            dirty[v] = 1
                            if not inq[i]:
                                inq[i] = 1
                                st.append(i)
                            break
                while pair_dup:
                    bit = pair_dup & -pair_dup
                    pair_dup ^= bit
                    mask = bit.bit_length() - 1
                    for i in unit:
                        d = dom[i]
                        if d != mask and d & mask:
                            nd = d & ~mask
                            if not nd:
                                return False
                            dom[i] = nd
                            changed = True
                            u, v = cell_units[i]
                            dirty[u] = 1
                            dirty[v] = 1
                            if not inq[i]:
                                inq[i] = 1
                                st.append(i)
            if not changed:
                return True

    def search(dom, stack):
        if not propagate(dom, stack):
            return None
        best = -1
        bestc = 99
        bestdeg = -1
        for i in range(m):
            c = PC[dom[i]]
            if c > 1 and (c < bestc or (c == bestc and degree[i] > bestdeg)):
                best = i
                bestc = c
                bestdeg = degree[i]
        if best < 0:
            return dom
        d = dom[best]
        bits = []
        while d:
            b = d & -d
            d ^= b
            bits.append(b)
        if len(bits) > 1:
            peer = peers[best]
            up = greater[best]
            down = smaller[best]

            def cost(b):
                v = b.bit_length()
                s = 0
                for p in peer:
                    if dom[p] & b:
                        s += 1
                for j in up:
                    s += PC[dom[j] & ~GT[v]]
                for j in down:
                    s += PC[dom[j] & ~LT[v]]
                return s

            bits.sort(key=cost)
        for b in bits:
            child = dom[:]
            child[best] = b
            got = search(child, (best,))
            if got is not None:
                return got
        return None

    sol = search(dom0, init)
    return [d.bit_length() for d in sol]


def solve_batch(data):
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    lines = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + n * n]
        pos += n * n
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        sol = solve(n, givens, ineqs)
        for r in range(n):
            lines.append(" ".join(DIGITS[v] for v in sol[r * n:(r + 1) * n]))
    return "\n".join(lines) + "\n"


def main():
    names = []
    if os.path.isdir("/input"):
        names = sorted(os.listdir("/input"))
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        out = solve_batch(data)
        os.makedirs("/output", exist_ok=True)
        stem = name[:-3] if name.endswith(".in") else name
        with open(os.path.join("/output", stem + ".out"), "w") as fh:
            fh.write(out)
    else:
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
