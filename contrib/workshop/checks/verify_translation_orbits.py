# SPDX-License-Identifier: MIT
"""Exact checks of the orbit, Fourier and energy arguments in TRANSLATION_ORBITS.md."""

from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    i, j, k = b
    return (y*k-z*j, z*i-x*k, x*j-y*i)


def primitive(a):
    d = gcd(*a)
    assert d
    if next(x for x in a if x) < 0:
        d = -d
    return tuple(x//d for x in a)


def cube(K):
    return product(range(-K, K+1), repeat=3)


def axes(k):
    a = next(primitive(cross(k, e)) for e in ((1, 0, 0), (0, 1, 0))
             if any(cross(k, e)))
    return a, primitive(cross(k, a))


def right_inverse():
    # Assemble all real Fourier polarization columns, reduce them to
    # scalar moments on quotient tori and reassemble the retained table.
    count = 0
    for K in range(1, 7):
        directions = set()
        for k in cube(K):
            if not any(k):
                continue
            a, b = axes(k)
            directions.update((a, b))
            assert (a, b) == axes(tuple(-v for v in k))
            assert not dot(a, b) and not dot(k, a) and not dot(k, b)
            assert primitive(cross(a, b)) == primitive(k)
            for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
                v = cross(k, e)
                ca, cb = F(dot(a, v), dot(a, a)), F(dot(b, v), dot(b, b))
                assert tuple(ca*x+cb*y for x, y in zip(a, b)) == v
                count += 1
        assert len(directions) <= (2*K+1)**3-1
    print("PASS quotient direction, conjugacy and interpolation columns", count)


def quotient_gram():
    # A positive nonuniform rational discrete patch in a quotient with
    # two frequencies and a mean. Gaussian integer characters at fourth roots.
    roots = ((1, 0), (0, 1), (-1, 0), (0, -1))
    patch = [(0, 0), (1, 0), (2, 0), (0, 1), (0, 2), (2, 3), (3, 2)]
    n = 5
    rows = [(1, *roots[i], *roots[j]) for i, j in patch]
    weights = [F(h, 28) for h in range(1, 8)]
    mat = [[sum(w*r[i]*r[j] for w, r in zip(weights, rows))
            for j in range(n)] + [int(i == j) for j in range(n)] for i in range(n)]
    for i in range(n):
        pivot = mat[i][i]
        assert pivot > 0
        mat[i] = [x/pivot for x in mat[i]]
        for j in range(n):
            if j != i:
                mat[j] = [x-mat[j][i]*y for x, y in zip(mat[j], mat[i])]
    for i in range(n):
        coeff = [r[n+i] for r in mat]
        lifts = [dot(row, coeff)*w for row, w in zip(rows, weights)]
        assert [dot(lifts, c) for c in zip(*rows)] == [int(i == j) for j in range(n)]
    print("PASS finite patch Gram right inverse and zero leakage between tested moments")


def tangent():
    basis = ((3, 1, 0), (1, 0, 2), (0, 1, 3))
    dual = [cross(basis[(i+1)%3], basis[(i+2)%3]) for i in range(3)]
    r = dot(basis[0], dual[0])
    assert abs(r) > 1
    speeds = ((1, 2, 3), (-2, 1, -4), (4, -5, 0))
    weights = (F(1, 4), F(1, 4), F(1, 2))
    mean = [dot(weights, x) for x in zip(*speeds)]
    variance = 0
    for k in cube(3):
        coeff = [dot(k, d) for d in dual]
        assert [dot(coeff, b) for b in zip(*basis)] == [r*x for x in k]
        y = [dot(k, c) for c in speeds]
        assert [dot(coeff, [dot(b, c) for b in basis]) for c in speeds] == [r*z for z in y]
        center = dot(k, mean)
        assert dot(weights, y) == center
        loss = dot(weights, [(z-center)**2 for z in y])
        variance += loss
        for prediction in (-2, 1, 3):
            assert dot(weights, [(z-prediction)**2 for z in y]) == loss+(prediction-center)**2
    assert variance == 28*49*F(369, 16)
    print("PASS orbit tangent relations and risk decomposition, total", variance)


def line_counts():
    # Test all slopes up to the largest possible nonsingleton step
    # for some reduced-size instances, using stronger deletions than
    # in the large-K theorem to exercise all cases.
    trials = 0
    for K, M in ((7, 1), (10, 2), (12, 3)):
        points = list(product(range(-K, K+1), repeat=2))
        slopes = [(a, b) for a in range(2*K+1) for b in range(-2*K, 2*K+1)
                  if (a > 0 or b > 0) and gcd(a, b) == 1]
        forbidden = set()
        for a, b in slopes:
            m = max(abs(a), abs(b))
            if m <= M:
                forbidden.update((i, j) for i, j in points if (a*i+b*j)**2 <= m*M)
        assert 0 < len(forbidden) <= 72*K*M*M
        allowed = set(points)-forbidden
        assert (0, 0) not in allowed and allowed
        for a, b in slopes:
            m = max(abs(a), abs(b))
            counts = {}
            for i, j in allowed:
                h = i*a+j*b
                counts[h] = counts.get(h, 0)+1
                # |t_y . v|^2 for t_y=(0,-j,i)/|y|, v=(-h,a,b)/norm.
                assert (b*i-a*j)**2 <= (i*i+j*j)*(a*a+b*b)
            for h, size in counts.items():
                assert (size-1)*m <= 2*K
                if m <= M:
                    assert h*h > m*M
                assert size*(a*a+b*b)*M <= 6*K*(a*a+b*b+h*h)
                trials += 1
    # Integer budget at true cutoffs, without materializing the full grids.
    for K in (*range(256, 512), 1023, 1024, 8191, 10000, 10**6, 10**8):
        M = isqrt(K)//16
        assert 1 <= M and K <= 1024*M*M
        removed = sum(8*m*(2*isqrt(m*M)+1)*(1+2*K//m) for m in range(1, M+1))
        assert removed <= 72*K*M*M
        assert (2*K+1)**2-removed >= 3*K*K
    print("PASS weighted resonance counts", trials, "and deletion budgets")


def diagonal():
    for K in range(2, 1026):
        q = (2*((K-1)//4)+1)*(2*(K//2)+1)*2*(K//2)
        assert K**3 <= 8*q
    # Polarization at one complex Fourier interaction after omission of i.
    count = 0
    for p in cube(1):
        if not any(p):
            continue
        for q in cube(1):
            if not any(q):
                continue
            k = tuple(i+j for i, j in zip(p, q))
            for a, b in product(axes(p), axes(q)):
                def one(v):
                    return tuple(dot(v, k)*x for x in v)
                s = tuple(x+y for x, y in zip(a, b))
                mixed = tuple(x-y-z for x, y, z in zip(one(s), one(a), one(b)))
                assert mixed == tuple(dot(a, k)*y+dot(b, k)*x for x, y in zip(a, b))
                assert dot(k, cross(k, cross(k, mixed))) == 0
                count += 1
    print("PASS finite channel floor and polarization symbols", count)


if __name__ == "__main__":
    right_inverse()
    quotient_gram()
    tangent()
    line_counts()
    diagonal()
