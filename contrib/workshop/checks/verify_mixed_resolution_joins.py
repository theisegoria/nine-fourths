# SPDX-License-Identifier: Apache-2.0
"""Exact finite checks for docs/MIXED_RESOLUTION_JOINS.md. Python 3.10+."""
from collections import Counter
from itertools import product
from math import gcd, lcm


def predicted(N, M):
    """Ordinary support, extra edge pairs and best guess mass in fine ticks."""
    g = gcd(N, M)
    n, m = N // g, M // g
    small = min(N, M)
    extra = 0 if N == M else small - 1 + max(0, small - g - 1)
    r = m if n >= m else max(0, 2*n - m)
    best = g * (n * min(n, m) - r*r // 4)
    return N + M - g, extra, best


def grids(N, M):
    """Read both records at midpoints and boundaries on a common grid."""
    L = lcm(N, M)
    cells, floors, resets = [], set(), set()
    for k in range(L):
        cells.append(((2*k+1)*N // (2*L), (2*k+1)*M // (2*L)))
        i, ri = divmod(k*N, L)
        j, rj = divmod(k*M, L)
        if ri == 0 or rj == 0:
            floors.add((i, j))
            resets.add((i if ri else 0, j if rj else 0))
    return cells, floors, resets


def best_hits(counts):
    winners = {}
    for (x, _), weight in counts.items():
        winners[x] = max(winners.get(x, 0), weight)
    return sum(winners.values())


def check_grids(limit):
    for N, M in product(range(1, limit+1), repeat=2):
        cells, floors, resets = grids(N, M)
        counts = Counter(cells)
        K, D, best = predicted(N, M)
        assert len(counts) == K and floors <= counts.keys()
        assert len(resets - counts.keys()) == D
        assert best_hits(counts) == best
        g = gcd(N, M)
        short = min(N, M) // g
        histogram = {k: 2*g for k in range(1, short)}
        histogram[short] = abs(N-M) + g
        assert Counter(counts.values()) == histogram
    print(f"Single-mode supports, masses and prediction passed for {limit**2} ordered grids")


def words(pair_rows, modes, side):
    return tuple(pair_rows[i][side] for i in modes)


def check_lists(limit):
    # Positions 0, 1, 2 label three distinct primes. Include the empty word,
    # permutations, repetitions and three or more shared coordinates.
    lists = [p for d in range(3) for p in product(range(3), repeat=d)]
    lists += [(0, 1, 2), (2, 0, 2, 1)]
    for N, M in product(range(1, limit+1), repeat=2):
        cells, _, resets = grids(N, M)
        L = len(cells)
        K, D, best = predicted(N, M)
        # All ordinary phase choices, with multiplicities for Haar mass.
        ordinary = list(product(cells, repeat=3))
        # At most one prime at an exact edge, by the argument in the note.
        pairs = set(cells)
        exceptional = [row for i in range(3) for row in product(
            *(resets if j == i else pairs for j in range(3)))]
        left = {p: [words(row, p, 0) for row in ordinary] for p in lists}
        right = {q: [words(row, q, 1) for row in ordinary] for q in lists}
        xedge = {p: [words(row, p, 0) for row in exceptional] for p in lists}
        yedge = {q: [words(row, q, 1) for row in exceptional] for q in lists}
        for p, q in product(lists, repeat=2):
            a, b, c = len(set(p)-set(q)), len(set(q)-set(p)), len(set(p)&set(q))
            counts = Counter(zip(left[p], right[q], strict=True))
            support = set(counts).union(zip(xedge[p], yedge[q], strict=True))
            assert len(counts) == N**a * M**b * K**c
            extra = c * D * K**(c-1) if c else 0
            assert len(support) == N**a * M**b * (K**c + extra)
            source = len(set(left[p]))
            trivial = not q or M == 1
            assert (len(counts) == source) == (trivial or (b == 0 and N % M == 0))
            assert (len(support) == source) == (trivial or (b == 0 and N == M))
            assert best_hits(counts) * M**b * L**c == L**3 * best**c
            if N == 4 and M == 2 and p == q == (0, 1):
                assert ((0, 0), (1, 0)) in support
                assert ((0, 0), (1, 1)) not in support
                assert len(counts) == 16 and len(support) == 24
    print(f"Joint carriers, translation and prediction passed for {limit**2 * len(lists)**2} list/grid pairs")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions execute")
    check_grids(64)
    check_lists(5)
