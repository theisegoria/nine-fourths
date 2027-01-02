# SPDX-License-Identifier: MIT
"""Rational checks of noisy local trace bounds. No numerical linear algebra."""

from fractions import Fraction as F
from itertools import product
from math import isqrt, prod
from random import Random


if not __debug__:
    raise SystemExit("Run without -O to enable the checks.")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def matmul(a, b):
    return [tuple(dot(x, y) for y in zip(*b)) for x in a]


def transpose(a):
    return list(zip(*a))


def hs(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def outer(a, b):
    return [tuple(x * y for y in b) for x in a]


def kron(a, b):
    return [tuple(x * y for x in u for y in v) for u in a for v in b]


def realign(a, n):
    pairs = list(product(range(n), repeat=2))
    return [tuple(a[i*n+j][k*n+l] for j, l in pairs) for i, k in pairs]


def projector(rows):
    basis = []
    for v in rows:
        for b in basis:
            coeff = F(dot(v, b), dot(b, b))
            v = tuple(x - coeff * y for x, y in zip(v, b))
        if dot(v, v):
            basis.append(v)
    m = len(rows[0])
    p = [tuple(sum(F(b[i] * b[j], dot(b, b)) for b in basis)
               for j in range(m)) for i in range(m)]
    assert p == transpose(p) == matmul(p, p)
    return p


def eye(n):
    return [tuple(int(i == j) for j in range(n)) for i in range(n)]


def target(n):
    return [(i*n+j, j*n+k, k*n+i) for i, j, k in product(range(n), repeat=3)]


def moment(n, sensor):
    """Trilinear target and local projections via independent coordinate sums."""
    p, q, r = sensor
    xs = target(n)
    return sum(p[a][i] * q[b][j] * r[c][k]
               for a, b, c in xs for i, j, k in xs)


def dimension(p):
    return sum(u[i] for i, u in enumerate(p))


def test_single():
    rng = Random(117)
    count = 0
    for n in (2, 3):
        for _ in range(24):
            sensor = [projector([tuple(rng.randrange(-2, 3) for _ in range(n*n))
                                 for _ in range(rng.randint(1, n*n))])
                      for _ in range(3)]
            a, b, c = map(dimension, sensor)
            p, q, r = [realign(x, n) for x in sensor]
            z = moment(n, sensor)
            assert z == hs(matmul(p, q), transpose(r))
            assert z**2 <= a*b*c
            assert 0 <= z <= min(a*n, b*n, c*n, a*b, b*c, a*c)
            if z**2 == a*b*c and z:
                # Triangle dimensions at equality.
                for u, v, w in ((a,b,c), (b,c,a), (c,a,b)):
                    dim2 = F(u*v, w)
                    k = isqrt(int(dim2))
                    assert k <= n and k*k == dim2
            count += 1
    return count


def test_perturbation():
    e = [eye(4)[0]]
    q = projector(e)
    for k in range(3, 24):
        p = projector([(k, 0, 0, 1)])
        eps = F(1, k*k+1)
        assert moment(2, (p, q, q)) == hs(p, q) == 1 - eps
        assert hs(p, p) + hs(q, q) - 2 * hs(p, q) == 2 * eps
    return 21


def apply_tensor(n, sensor, vector):
    """Apply three projectors to a coefficient tensor without materializing H."""
    v = vector
    for leg, p in enumerate(sensor):
        out = {}
        for idx, x in v.items():
            for i in range(n*n):
                y = p[i][idx[leg]]
                if y:
                    new = idx[:leg] + (i,) + idx[leg+1:]
                    out[new] = out.get(new, 0) + x * y
        v = out
    return v


def add(*vectors):
    out = {}
    for v in vectors:
        for i, x in v.items():
            out[i] = out.get(i, 0) + x
    return {i: x for i, x in out.items() if x}


def scale(t, d):
    return {i: t*x for i, x in d.items() if t*x}


def ip(u, v):
    return sum(x * v.get(i, 0) for i, x in u.items())


def sq(v):
    return ip(v, v)


def reshuffle(n, v):
    pairs = list(product(range(n), repeat=3))
    return [tuple(v.get((a*n+b, c*n+d, e*n+f), 0) for a, c, e in pairs)
            for f, b, d in pairs]


def test_balance():
    n = 3
    lines = [(1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)]
    tau = {x: 1 for x in target(n)}
    image = []
    for z in lines:
        i = projector([z])
        j = eye(n)
        s = (kron(i,j), kron(j,j), kron(j,i))
        u = apply_tensor(n, s, tau)
        assert reshuffle(n, u) == kron(kron(i,j),j)
        assert sq(u) == moment(n, s) == n*n
        image.append(u)
    assert add(*image) == scale(F(4,3), tau)
    for variance in (F(1,7), F(9), F(13,8)):
        shrink = 1/(F(4,3) + variance)
        risk = sq(add(tau, scale(-shrink, add(*image))))
        risk += variance * shrink**2 * sum(map(sq, image))
        assert risk / n**3 == variance * shrink
    return len(lines)


def solve(a, b):
    rows = [[F(x) for x in r] + [F(t)] for r, t in zip(a, b)]
    for i, r in enumerate(rows):
        # Positive definite matrices permit unpivoted elimination.
        assert r[i] > 0
        rows[i] = [x / r[i] for x in r]
        for j, s in enumerate(rows):
            if i != j:
                rows[j] = [y - s[i]*x for x, y in zip(rows[i], s)]
    return [r[-1] for r in rows]


def check_risk(sensors, variance, n=2):
    tau = {x: 1 for x in target(n)}
    u = [apply_tensor(n, s, tau) for s in sensors]
    q = sum(map(sq, u))
    dims = [prod(map(dimension, s)) for s in sensors]
    assert all(x == isqrt(int(x))**2 for x in dims)
    budget = sum(isqrt(int(x)) for x in dims)
    assert q <= budget
    d = F(budget, n**3)
    t = 1/(d + variance)
    indices = list(product(range(n*n), repeat=3))
    # Independently build and solve the normal equations in full space.
    matrix = [[sum(p[a][i] * q[b][j] * r[c][k] for p, q, r in sensors)
               + variance * int((a,b,c) == (i,j,k)) for i,j,k in indices]
              for a,b,c in indices]
    sol = solve(matrix, [tau.get(i, 0) for i in indices])
    x = {i: y for i, y in zip(indices, sol) if y}
    opt = [apply_tensor(n, s, x) for s in sensors]
    risks = []
    for values in (opt, [scale(F(j-1,4), v) for j, v in enumerate(u)]):
        f = add(*values)
        risk = sq(add(f, scale(-1,tau))) + variance * sum(map(sq,values))
        gap = sq(add(f, scale(-d*t,tau)))
        gap += variance * sum(sq(add(y,scale(-t,v))) for y,v in zip(values,u))
        gap += variance * t*t * (budget-q)
        assert risk == n**3 * variance * t + gap
        risks.append(risk)
    assert risks[0] == variance * ip(x,tau) <= risks[1]
    defect = add(*u, scale(-d, tau))
    correction = ip(defect, add(tau, scale(-1/t, x)))
    assert correction >= 0
    assert risks[0] == n**3 * variance * t + variance * t*t * (budget-q+correction)
    return risks[0] - n**3 * variance * t


def test_risks():
    unit = [projector([e]) for e in eye(4)]
    exact = [(unit[i],unit[j],unit[k]) for i,j,k in target(2)]
    tilt = projector([(3,0,0,1)])
    count = 0
    for v in (F(1,3), F(3,2)):
        assert check_risk(exact, v) == 0
        assert check_risk(exact * 2, v) == 0
        assert check_risk(exact[1:], v) > 0
        assert check_risk(exact + [(tilt,unit[0],unit[0])], v) > 0
        count += 4
    return count


if __name__ == "__main__":
    print("independent realignment checks", test_single())
    print("sharp square-root perturbations", test_perturbation())
    print("nonintegral tight-frame sensors", test_balance())
    print("full risk and spectral gaps", test_risks())
