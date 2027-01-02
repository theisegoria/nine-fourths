"""Exact regressions for NULL_WASTE.md, standard library Python 3.10+."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def tetrahedron():
    # Store spatial components multiplied by sqrt(3).
    vertices = [(1, x, y, x*y) for x, y in product((-1, 1), repeat=2)]
    for i, x in enumerate(vertices):
        for j, y in enumerate(vertices):
            assert dot(x, y) == 4*int(i == j)
        assert x[1]**2-x[2]**2 == 0
        # Omit x. Its row in scaled coordinates kills every other ray.
        assert [dot(x, y)**2 for y in vertices].count(0) == 3
    checked = 0
    for a, b in product(range(-6, 7), repeat=2):
        # Reflect a vertex across a rational plane to sample the sphere.
        v = (1, a, b)
        t = Q(2*sum(v), dot(v, v))
        x = (1, *(1-t*z for z in v))
        assert dot(x, x) == 4
        beta = [Q(dot(x, y), 4) for y in vertices]
        assert tuple(dot(beta, axis) for axis in zip(*vertices)) == x
        assert sum(map(abs, beta)) <= 2
        for values in product((-1, 1), repeat=4):
            covector = tuple(Q(dot(values, axis), 4) for axis in zip(*vertices))
            assert tuple(dot(covector, y) for y in vertices) == values
            assert dot(covector, x)**2 <= sum(map(abs, beta))**2
            checked += 1
    # At the antipode of the first vertex the bound is attained.
    assert dot((1, -1, -1, -1), (Q(1, 2),) + (Q(-1, 2),)*3)**2 == 4
    return checked


def simplex():
    for d in range(3, 65):
        m = d-1
        attained = False
        for r in range(d+1):
            a = Q(2*r-d, d)
            # Norm squared computed by summing diagonal and off-diagonal
            # terms of the signed Gram form.
            norm2 = Q(m*m, d*d)*(d-Q((2*r-d)**2-d, m))
            assert norm2 == m*(1-a*a)
            # Cauchy gap for the vectors (a,sqrt(1-a²)) and (1,sqrt(m)).
            attained |= a > 0 and m*a*a == 1-a*a
        assert attained == (isqrt(d)**2 == d)


def asymmetric():
    # Unit vertices e_1,...,e_m,-e_1. Dual affine coordinates
    # for the two poles are (1 ± x_1 - sum_{j>1} x_j)/2.
    count = 0
    for d in range(3, 11):
        m = d-1
        axes = [tuple(Q(i == j) for j in range(m)) for i in range(m)]
        vertices = axes+[tuple(-x for x in axes[0])]
        a = [Q(1, 2)]+[Q(0)]*(m-1)+[Q(1, 2)]
        b = [(Q(1, 2),)+(-Q(1, 2),)*(m-1), *axes[1:], (-Q(1, 2),)*m]
        for i, (c, row) in enumerate(zip(a, b, strict=True)):
            assert [c+dot(row, u) for u in vertices] == [i == j for j in range(d)]
        defect = sum((x-(1-c)*y)**2 for c, row, u in zip(a, b, vertices, strict=True)
                     for x, y in zip(row, u, strict=True))
        assert defect == Q(m-1, 2) > 0
        totals = [Q(0)]*(d+1)
        sizes = [0]*(d+1)
        for signs in product((-1, 1), repeat=d):
            r = signs.count(1)
            norm2 = sum(dot(signs, col)**2 for col in zip(*b))
            totals[r] += norm2-(dot(signs, a)-Q(sum(signs), d))**2
            sizes[r] += 1
            count += 1
        for r, total in enumerate(totals):
            alpha = Q(2*r-d, d)
            assert total/sizes[r] == (1-alpha**2)*(m+d*defect/m)
    return count


def two_points():
    for d, eps, gap in product(range(3, 9), (Q(1, 10), Q(1, 10**9)), (1, 10**6)):
        eta = [-1]+[1]*(d-1)
        tensors = [[1+f*z+eps*(j == 1) for j, z in enumerate(eta)]
                   for f in (0, gap)]
        for tensor in tensors:
            assert tensor[1]-tensor[2] == eps
            for j in range(1, d):
                assert tensor[0]+tensor[j]-2 == eps*(j == 1)
        for cosmological in (0, Q(gap, 2)+Q(d-2, 2), -gap):
            residuals = [1-Q(sum(eta), 2)+cosmological-t[2] for t in tensors]
            assert residuals[0]-residuals[1] == gap
            assert max(map(abs, residuals)) >= Q(gap, 2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print("Tetrahedral sign and direction checks", tetrahedron())
    simplex()
    print("Asymmetric sign checks", asymmetric())
    two_points()
    print("Simplex dimensions 3–64 and 24 two-point models passed")
