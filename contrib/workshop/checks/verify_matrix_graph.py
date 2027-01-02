# SPDX-License-Identifier: MIT
"""Integer and rational tests for MATRIX_GRAPH.md. Standard library only."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, isqrt

if not __debug__:
    raise SystemExit("Run without -O so that assertions execute.")

AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def sq(x):
    return dot(x, x)


def cross(x, y):
    return tuple(x[i-2]*y[i-1] - x[i-1]*y[i-2] for i in range(3))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def times(x, k):
    return tuple(k*a for a in x)


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def proj(p, x):
    """Numerator of the orthogonal projection, denominator p.p."""
    return sub(times(x, sq(p)), times(p, dot(x, p)))


def raw(r, u, v):
    return plus(times(u, dot(r, v)), times(v, dot(r, u)))


def block_square(p, q, r, c):
    # Compute the whole coefficient matrix without the cross-product test.
    a, b = proj(p, r), proj(p, c)
    d, e = proj(q, c), proj(q, r)
    return F(sum((x*z+y*w)**2 for x, y in zip(a, b) for z, w in zip(d, e)),
             (sq(p)*sq(q))**2)


def shells():
    count = 0
    for k in (1, 2, 3, 6):
        for r in ((1, 0, 0), (0, -1, k), (k, k, k), (-k, k, 0), (-1, 1, -1)):
            for e in AXES:
                c = cross(r, e)
                if not any(c):
                    continue
                mass = 0
                for p in product(range(-k, k+1), repeat=3):
                    q = sub(r, p)
                    if not any(q) or not any(p) or max(map(abs, q)) > k:
                        continue
                    x = block_square(p, q, r, c)
                    assert F(dot(cross(c, r), p)**2, sq(p)) <= x <= 2*sq(r)*sq(c)
                    mass += x
                    count += 1
                assert 36*mass >= k**3*sq(r)*sq(c)
    return count


def pressure():
    count = 0
    pts = [p for p in product((-1, 0, 1), repeat=3) if any(p)]
    for p, q in product(pts, repeat=2):
        if sq(p) > sq(q):
            continue
        r = plus(p, q)
        for a, b in product(AXES, repeat=2):
            u, v = proj(p, a), proj(q, b)
            w = raw(r, u, v)
            assert dot(r, w) == 2*dot(p, v)*dot(q, u)
            assert dot(r, w)**2 <= 4*sq(r)*sq(p)*sq(u)*sq(v)
            count += 1
    for k, i, m0 in product((8, 16, 40), range(3), range(2)):
        m = (1, k//8)[m0]
        r = ((k, k, -k), (k, 1, 0), (0, k//2, -1))[i]
        pts = list(product(*(range(m, 2*m+1) if x >= 0 else range(-2*m, -m+1)
                             for x in r)))
        assert all(max(map(abs, sub(r, p))) <= k and sq(sub(r, p)) for p in pts)
        for a in AXES:
            c = cross(a, r)
            if any(c):
                assert 144*sum(block_square(p, sub(r, p), r, c) for p in pts) >= (
                    len(pts)*sq(r)*sq(c))
        count += 1
    return count


def triangles():
    count = 0
    for k, m in ((16, 3), (64, 7), (128, 15)):
        a = []
        for i, j in product(range(m), repeat=2):
            p, q = (k//2+i, k//2, 0), (k//2-j, 0, k//2)
            r = plus(p, q)
            u, v = AXES[2], AXES[1]
            w = proj(r, raw(r, u, v))
            b = F(w[0], sq(r)*k) if max(r) <= k else 0
            if i == 0:
                a.append(b)
            assert b == (a[j-i] if j >= i else 0)
            count += 1
        assert a[0] == -F(1, 3)
        assert sum(abs(x-y) for x, y in zip(a, a[1:])) < abs(a[0])/2
    return count


def rank(rows, prime):
    pivots = {}
    for row in rows:
        row = [x % prime for x in row]
        for i, a in enumerate(row):
            if not a:
                continue
            if i not in pivots:
                t = pow(a, -1, prime)
                pivots[i] = [x*t % prime for x in row]
                break
            row = [(x-a*y) % prime for x, y in zip(row, pivots[i])]
    return len(pivots)


def powers(order):
    p = order + 1
    while any(p % i == 0 for i in range(2, isqrt(p)+1)):
        p += order
    z = next(x for x in range(2, p) if pow(x, order, p) == 1
             and all(pow(x, j, p) != 1 for j in range(1, order)))
    return p, z


def annihilators():
    for radius, degree in product(range(6), range(3)):
        n = (2*radius+1)*(degree+1)
        m = 4*(n+1)+1
        p, z = powers(m)
        rows = [[pow(z, j*x, p)*x**a for j in range(-radius, radius+1)
                 for a in range(degree+1)] for x in range(1, n+1)]
        assert rank(rows, p) == n
        assert rank(rows[:-1], p) == n-1
    for pts, expected in ((AXES, 24), (AXES+((1, 1, 1),), 27)):
        rows = []
        for p, q, a, b, scale in product(pts, pts, AXES, AXES, (1, 2)):
            r = plus(times(p, scale), q)
            rows.append([x*y*z for x, y, z in product(r, cross(p, a), cross(q, b))])
        assert rank(rows, 1009) == expected


def taps():
    # Differentiate the Lagrange interpolant independently of the series.
    last = {0: F(1)}
    total = {}
    c = F(1)
    for r in range(1, 22):
        for i, x in last.items():
            for j in (-1, 1):
                total[i+j] = total.get(i+j, 0) + c*x*j/2
        for j in range(1, r+1):
            assert total[j] == F((-1)**(j+1)*comb(2*r, r-j), j*comb(2*r, r))
            assert total[-j] == -total[j]
        assert [sum(x*j**d for j, x in total.items()) for d in range(2*r+1)] == (
            [0, 1]+[0]*(2*r-1))
        c *= F(2*r, 2*r+1)
        assert c == F(4**r*factorial(r)**2, factorial(2*r+1))
        last = {i: (2*last.get(i, 0)-last.get(i+1, 0)-last.get(i-1, 0))/4
                for i in range(-r, r+1)}


def halos():
    count = 0
    for k in (3, 5, 8, 11):
        n = 4*k+1
        for r in range(1, k+1):
            blocks = n//r
            for x in range(n):
                f = min(x//r, blocks-1)
                for d in range(-r, r+1):
                    y = (x+d) % n
                    g = min(y//r, blocks-1)
                    assert (f-g) % blocks in {0, 1, blocks-1}
                    assert 0 <= x-f*r+r+d < 4*r
                    assert (x-f*r+r+d) % (8*r+1) == x-f*r+r+d
                count += 1
    return count


def main():
    counts = shells(), pressure(), triangles(), halos()
    assert counts == (18556, 4158, 283, 903), counts
    annihilators()
    taps()
    print("matrix graph: projected blocks, pressure/shells, triangles, halos", counts)
    print("18 confluent systems, divergence ranks 24/27, 21 exact derivative filters")


if __name__ == "__main__":
    main()
