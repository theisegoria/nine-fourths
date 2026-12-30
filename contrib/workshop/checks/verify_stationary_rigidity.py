# SPDX-License-Identifier: MIT
"""Exact finite certificates for STATIONARY_RIGIDITY.md. Standard library."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial, prod

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

I = range(3)
E = tuple(tuple(int(i == j) for j in I) for i in I)
ZERO = tuple((0, 0, 0) for i in I)


def mat(f):
    return tuple(tuple(f(i, j) for j in I) for i in I)


def product3(a, b):
    return mat(lambda i, j: sum(a[i][k]*b[k][j] for k in I))


def linear(a, t, b):
    return mat(lambda i, j: a[i][j] + t*b[i][j])


def norm2(a):
    return sum(x*x for row in a for x in row)


def gradient():
    """Nilpotent examples including full rank-two shear interactions."""
    tested = 0
    for a, b, c in product(range(-2, 3), repeat=3):
        base = ((0, 0, 0), (a, 0, 0), (b, c, 0))
        for p in permutations(I):
            n = mat(lambda i, j: base[p[i]][p[j]])
            n2 = product3(n, n)
            assert norm2(n2) == a*a*c*c
            assert product3(n2, n) == ZERO
            for t in (F(-7, 5), F(1, 3), F(5)):
                inverse = linear(linear(E, -t, n), t*t, n2)
                assert product3(linear(E, t, n), inverse) == E
                at = linear(n, -t, n2)
                assert product3(n, inverse) == at
                change = norm2(linear(n, -2*t, n2))-2*norm2(at)+norm2(n)
                assert change == 2*t*t*norm2(n2)
                tested += 1
    print("Ballistic inverse, gradient and finite difference checks", tested)


def plateau():
    """Finite cyclic check of volume, advection and atom cancellations.

    The cyclic model is only an identity check. The real-time proof
    uses the differentiable particle map and continuous time averages.
    """
    # Length four makes the Fourier characters Gaussian integers.
    roots = (1, -1j, -1, 1j)
    sites = list(product(range(4), repeat=3))
    active = (1, 1, -1, -1)
    passive = (2, 0, -3, 0)
    wave = (1, 0, -1, 0)

    def velocity(v, t):
        x, y, _ = v
        return (0, active[x], passive[x]*wave[(y-t*active[x]) % 4])

    def dot(k, x):
        return sum(i*j for i, j in zip(k, x))

    states = {x: velocity(x, 0) for x in sites}
    assert all(sum(v[j] for v in states.values()) == 0 for j in I)
    counts = Counter()
    for t in range(4):
        flow = {x: tuple((x[i]+t*v[i]) % 4 for i in I) for x, v in states.items()}
        assert set(flow.values()) == set(sites)
        assert all(velocity(flow[x], t) == states[x] for x in sites)
        for k in sites:
            coeff = sum(velocity(x, t)[2]*roots[dot(k, x) % 4] for x in sites)
            atoms = Counter()
            for x, v in states.items():
                atoms[dot(k, v)] += v[2]*roots[dot(k, x) % 4]
            assert coeff == sum(a*roots[t*w % 4] for w, a in atoms.items())
            for w, a in atoms.items():
                if k[2] or k[1] % 2 == 0:
                    assert a == 0
                if a:
                    assert abs(w) == k[1] and k[2] == 0
                if w:
                    counts[bool(a)] += 1
    assert counts[False] and counts[True]
    print("Moving shear, weighted and cancelled nonzero levels", dict(counts))


def triangular():
    # The normalized triangle on [0,2] is the sum of two U[0,1] draws.
    for j in range(18):
        moment = F(1, j+2) + 2*F(2**(j+1)-1, j+1) - F(2**(j+2)-1, j+2)
        assert moment == sum(F(comb(j, i), (i+1)*(j+1-i)) for i in range(j+1))
        assert (j+1)*(j+2)*moment == 2**(j+2)-2
    for n in range(2, 100):
        # The tail sum for j>n is bounded by the integral 1/n.
        assert 1+2*(sum(F(1, j*j) for j in range(1, n+1))+F(1, n)) < 5
    assert 1 - 2*F(1, 2)+F(1, 3) == F(1, 3)
    print("Triangle moments, shell sum and pressure time constants passed")


def gaussian():
    # Derive the signed polynomial g directly, by differentiating phi.
    # Coordinates are x1, x2, y(-1), y0, y1, y2; negatives are conjugates.
    beta = (0, 1, -1, 2)
    weight = Counter()
    for p in permutations(range(4)):
        if p[0] == 0 or p[1] == 1:
            continue
        sign = (-1)**sum(i > j for r, i in enumerate(p) for j in p[r+1:])
        variables = (-beta[p[0]], 1-beta[p[1]], 5-beta[p[2]], -4-beta[p[3]])
        poly = Counter({(): sign})
        for j in variables:
            updated = Counter()
            for key, coeff in poly.items():
                updated[tuple(sorted(key+(-j,)))] -= coeff
                if j in key:
                    left = list(key)
                    left.remove(j)
                    updated[tuple(left)] += key.count(j)*coeff
            poly = updated
        weight.update(poly)
    g = {k: v for k, v in weight.items() if v}
    assert len(g) == 16
    assert all(g[tuple(sorted(-j for j in k))] == v for k, v in g.items())
    g2 = Counter()
    for x, a in g.items():
        for y, b in g.items():
            g2[tuple(sorted(x+y))] += a*b

    def moment(x):
        powers = Counter(x)
        if any(powers[j] != powers[-j] for j in range(1, 7)):
            return 0
        return prod(factorial(powers[j]) for j in range(1, 7))

    active = (-2, -1, 1, 2)
    gg = ((156, -4, -8, 0), (-4, 276, -32, -8),
          (-8, -32, 276, -4), (0, -8, -4, 156))
    sums = [0, 0, 0]
    for i, s in enumerate(active):
        for j, d in enumerate(active):
            ys = [(s, -d, v+4, -w-4) for v, w in product(beta, repeat=2)
                  if s+v == d+w]
            row = [sum(c*moment(x+y) for x, c in p.items() for y in ys)
                   for p in ({(): 1}, g, g2)]
            assert row == [4*int(i == j), 0, gg[i][j]]
            for h in range(3):
                sums[h] += s*d*row[h]
    assert sums == [40, 0, 1896]
    mixed = (1+F(1, 16))*(40+F(1896, 36))/3
    assert mixed == F(2363, 72) < 40
    assert 42**2+24**2+9**2 == 2421
    assert mixed*2421/2 == F(635647, 16)
    assert mixed*2421/3 == F(635647, 24)
    print("Independent Gaussian differentiation, interaction row", sums)


def pressure_algebra():
    """Exact gradient and Hessian identities, sampled on solenoidal jets."""
    from random import Random
    rand = Random(1)
    for _ in range(100):
        a = mat(lambda i, j: rand.randint(-9, 9))
        a = mat(lambda i, j: -a[0][0]-a[1][1] if i == j == 2 else a[i][j])
        h = mat(lambda i, j: rand.randint(-9, 9))
        h = mat(lambda i, j: h[max(i, j)][min(i, j)])
        a2 = product3(a, a)
        trace2 = sum(a2[i][i] for i in I)
        h = mat(lambda i, j: -trace2-h[0][0]-h[1][1] if i == j == 2 else h[i][j])
        at = mat(lambda i, j: a[j][i])
        c = linear(linear(linear(a2, 1, product3(a, at)), 1, product3(at, a)),
                   -norm2(a), E)

        def pair(x, y):
            return sum(x[i][j]*y[i][j] for i, j in product(I, repeat=2))

        b = linear(a2, 1, h)
        derivative = pair(b, a2) + pair(a, linear(product3(b, a), 1, product3(a, b)))
        assert derivative == norm2(a2) + pair(h, c)
        # Hessian of u as a sum of solenoidal plane-wave symbols.
        terms = []
        for _ in range(4):
            k = [rand.randint(-3, 3) for _ in I]
            v = [rand.randint(-3, 3) for _ in I]
            pol = [v[(i+1)%3]*k[(i+2)%3]-v[(i+2)%3]*k[(i+1)%3] for i in I]
            terms.append((k, pol))
        u = [[[sum(w[i]*k[j]*k[l] for k, w in terms) for l in I]
              for j in I] for i in I]
        assert all(sum(u[i][i][j] for i in I) == 0 for j in I)
        lap = [sum(u[i][j][j] for j in I) for i in I]
        for i in I:
            direct = sum(
                u[i][k][j]*a[k][j] + a[i][k]*u[k][j][j]
                + u[i][k][j]*a[j][k] + a[i][k]*u[j][k][j]
                + u[k][i][j]*a[k][j] + a[k][i]*u[k][j][j]
                - 2*a[j][k]*u[j][k][i] for j, k in product(I, repeat=2)
            )
            reduced = sum(u[i][j][k]*(a[j][k]+a[k][j])-a[j][k]*u[j][k][i]
                          for j, k in product(I, repeat=2))
            reduced += sum((a[i][j]+a[j][i])*lap[j] for j in I)
            assert direct == reduced
    print("Pressure contraction and row divergence for 100 exact jets passed")


if __name__ == "__main__":
    gradient()
    plateau()
    triangular()
    gaussian()
    pressure_algebra()
