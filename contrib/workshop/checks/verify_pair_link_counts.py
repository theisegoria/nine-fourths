# SPDX-License-Identifier: Apache-2.0
"""Exact finite identities in docs/PAIR_LINK_COUNTS.md. Standard library only."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod
from random import Random

if not __debug__:
    raise SystemExit("Assertions are required. Rerun without -O.")


def cycles(a):
    """Unoriented cycles including the three in a complete four-vertex graph."""
    total = 0
    for i, j, k, l in combinations(range(len(a)), 4):
        for h, u, v in ((j, k, l), (j, l, k), (k, j, l)):
            total += a[i][h]*a[h][u]*a[u][v]*a[v][i]
    return total


def matrix(n, edges):
    a = [[0]*n for _ in range(n)]
    for (i, j), w in edges.items():
        assert i < j
        a[i][j] = a[j][i] = w
    return a


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def norm(a, off=False):
    return sum(v*v for i, row in enumerate(a) for j, v in enumerate(row) if not off or i != j)


def half_edge(a, i, j):
    """Fourier exponent of z̄ᵢ zⱼ."""
    return tuple(int(k == j)-int(k == i) for k in range(len(a)))


def fourier(a, t):
    """Raw X² and 2Γ via Fourier convolution and angular derivatives."""
    terms = [(i, j, half_edge(a, i, j)) for i in range(len(a))
             for j in range(len(a)) if a[i][j]]
    square, twice_gamma = defaultdict(int), defaultdict(int)
    for i, j, p in terms:
        for h, l, q in terms:
            key = tuple(x+y for x, y in zip(p, q))
            square[key] += a[i][j]*a[h][l]
            # b_i(T) = sum_j T_ij (z̄ᵢzⱼ − z̄ⱼzᵢ)/(2i).
            twice_gamma[key] += q[i]*t[i][j]*a[h][l]
            reverse = tuple(y-x for x, y in zip(p, q))
            twice_gamma[reverse] -= q[i]*t[i][j]*a[h][l]
    zero = (0,)*len(a)
    # Integration by parts with f(X) = X and X³.
    assert twice_gamma[zero] == 2*square[zero] == 2*norm(a)
    fourth = sum(v*v for v in square.values())
    assert 2*fourth == 3*sum(v*twice_gamma[k] for k, v in square.items())
    return fourth, sum(v*v for k, v in twice_gamma.items() if k != zero)


def graph(a):
    """Keep integer A, normalize X by sqrt(s) only at the end."""
    n = len(a)
    s, cycle = norm(a), cycles(a)
    d = [sum(x*x for x in row) for row in a]
    delta2 = Q(2*max(x*x for row in a for x in row), s)
    high = [u*u > delta2*s*s for u in d]
    t = [[x*(1+int(high[j])-int(high[i])) for j, x in enumerate(row)]
         for i, row in enumerate(a)]
    fourth, four_var = fourier(a, t)
    assert fourth == 3*s*s-3*sum(x**4 for row in a for x in row)+48*cycle
    tr4 = norm(multiply(a, a))
    assert tr4 == 2*sum(x*x for x in d)-sum(x**4 for row in a for x in row)+8*cycle
    e = [sum(x*x for j, x in enumerate(row) if not high[j])
         for i, row in enumerate(a) if high[i]]
    r = tr4-2*sum(x*x for x in e)
    off = norm(multiply(a, t), off=True)
    remainder = sum(d[i]*sum(x*x for x in row) for i, row in enumerate(t))
    assert four_var <= 4*off+8*remainder
    assert off <= 3*r
    # C4 for normalized coefficients c_e is 4*cycle/s².
    assert max(0, r-8*cycle)**2 <= 4*delta2*s**4
    assert remainder**2 <= 16*delta2*s**4
    assert max(0, four_var-96*cycle)**2 <= 56**2*delta2*s**4
    return sum(high)


def graph_tests():
    count = 0
    # All nonzero signed graphs on four vertices, with every chord pattern.
    for gains in product((-1, 0, 1), repeat=6):
        if any(gains):
            graph(matrix(4, dict(zip(combinations(range(4), 2), gains))))
            count += 1
    rng = Random(414)
    for n in range(5, 10):
        for _ in range(8):
            graph(matrix(n, {e: rng.randrange(-2, 3) for e in combinations(range(n), 2)}))
            count += 1
    # Exercise a nonempty high block with both internal and crossing edges.
    # The extra low–low edges also exercise the mixed block products.
    for extra in range(3):
        edges = {(i, j): rng.choice((-1, 1)) for i in (0, 1) for j in range(2, 18)}
        edges[0, 1] = 1
        for i in range(extra):
            edges[2+i, 3+i] = -1
        assert graph(matrix(18, edges)) == 2
        count += 1
    return count


def two_hubs():
    for m in range(2, 25):
        edges = {(i, j): 1 for i in (0, 1) for j in range(2, 2+m)}
        a = matrix(m+2, edges)
        assert Q(cycles(a), (2*m)**2) == Q(m-1, 8*m)
        if m <= 8:
            fourth, _ = fourier(a, a)
            assert Q(fourth, norm(a)**2) == Q(9, 2)-Q(9, 4*m)
        if m % 2 == 0:
            for j in range(2, 2+m//2):
                edges[1, j] = -1
            assert Q(cycles(matrix(m+2, edges)), (2*m)**2) == -Q(1, 8*m)


def interpolation():
    """Check the 15-by-15 monomial evaluation matrix with exact row operations."""
    points = [(i, j) for i in range(5) for j in range(5-i)]
    rows = [[Q(x**i*y**j) for i, j in points] for x, y in points]
    assert len(rows) == 15
    for i, pivot in enumerate(rows):
        assert pivot[i] != 0
        for row in rows[i+1:]:
            ratio = row[i]/pivot[i]
            row[:] = [b-ratio*a for a, b in zip(pivot, row)]
    assert prod(row[i] for i, row in enumerate(rows)) != 0


if __name__ == "__main__":
    print("Signed graphs with exact Fourier and matrix checks:", graph_tests())
    two_hubs()
    interpolation()
    print("Two-hub examples m=2,…,24 and 15-direction interpolation passed")
