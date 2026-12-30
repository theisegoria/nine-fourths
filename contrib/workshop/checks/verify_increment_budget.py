# SPDX-License-Identifier: MIT
"""Exact checks of the increment-order obstruction. Standard library only."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product

if not __debug__:
    raise SystemExit("Run without -O to keep the checks enabled.")


def sign(p):
    return (-1)**sum(x > y for i, x in enumerate(p) for y in p[i+1:])


def f(h):
    assert 1 <= abs(h) <= 3
    return h, 0


def g(p, conjugate=False):
    assert -3 <= p <= 0
    return (-p, -1) if conjugate else (p, 1)


def monomial(terms):
    return tuple(sorted(terms))


def conjugate(symbol):
    return tuple(-x for x in symbol)


def determinant():
    # Keys are Wirtinger derivatives, labeled by their actual wave.
    out = Counter()
    for p in permutations(range(4)):
        if p[0] == 0 or p[1] == 3:
            continue
        v = (f(-p[0]), f(3-p[1]), g(-p[2]), g(p[3]-3, True))
        assert all(sum(row) == 0 for row in zip(*v))
        out[monomial(v)] += sign(p)
    assert all(out[monomial(map(conjugate, v))] == w for v, w in out.items())
    assert sum(map(abs, out.values())) <= 24
    return out


def three_points():
    # Expand the determinant on symbolic probes in three positions.
    # Include a fictitious zero-frequency derivative in the expansion.
    # Its factor is the sum of the test weights, identically zero.
    # Each monomial records the position chosen for each row, along
    # with the total x-frequency at each position. All other phase
    # and probe components depend only on those row choices.
    value = Counter()
    for assignment in product(range(3), repeat=4):
        for p in permutations(range(4)):
            phase = [0]*3
            for s, a, b in zip(assignment, (0, 3, 0, 3), p):
                phase[s] += a-b
            value[assignment, tuple(phase)] += sign(p)
    assert not any(value.values())
    return len(value)


def distribution():
    # z_j for positive frequencies 1..3 and y_{-3},...,y_0.
    # Product of 7 unit complex Gaussian densities is the reference.
    # Hessian of the narrower circular Gaussian exp(-2|z|^2)
    # contributes 4|z|^2-2. Distinct first derivatives contribute
    # a product bounded by 4r^2. Two y-derivatives obey the same bound.
    # Conjugate pairs are allowed but derivatives never repeat.
    d = determinant()
    for v in d:
        assert len(set(v)) == 4
    assert 24 * 128 * (32 + 16 + 4) < 2**18
    return d


def check_target(d):
    # N_k = i * sum z_{k-p} y_p, ky=1. Negative ky by reality.
    # The fourth derivative of each monomial is its differential
    # coefficient, as the derivatives in each nonzero term are distinct.
    pairs = {k: [(f(h), g(p)) for h in (*range(-3, 0), *range(1, 4))
                 for p in range(-3, 1) if h+p == k] for k in range(-6, 4)}
    weight, change = {}, {}
    for k, v in pairs.items():
        assert len(v) == len(set(v))
        weight[k] = len(v)
        for ell, w in pairs.items():
            value = sum(d[monomial(x + tuple(map(conjugate, y)))]
                        for x in v for y in w)
            if k == ell:
                change[k] = value
            else:
                assert value == 0
    assert list(weight.values()) == [1, 2, 3, 3, 3, 3, 3, 3, 2, 1]
    assert {k: v for k, v in change.items() if v} == {-2: -2, -1: 2}
    t = Q(1, 2**18)
    loss = 45 - t
    for scale, minimal in ((0, 2), (t, 1)):
        ev = sorted([w + scale * change[k] for k, w in weight.items()]*2,
                    reverse=True)
        assert sum(ev) == 48 and ev[-1] > 0 and ev[0] == 3 + 2*scale
        assert next(j for j in range(len(ev)+1) if sum(ev[j:]) <= loss) == minimal
    return weight, change


def polar_recovery():
    # Expand (A-B)⊙(A-B)⊗(C-D)⊙(C-D) with symmetric pairs
    # and retain the terms in which every location is used.
    a = Counter()
    for x in product(range(2), repeat=2):
        for y in product((2, 3), repeat=2):
            terms = x+y
            if len(set(terms)) == 4:
                a[tuple(sorted(terms))] += (-1)**sum(i % 2 for i in terms)
    assert a == {(0, 1, 2, 3): 4}
    b = Counter()
    for x in product(range(2), repeat=2):
        if len(set(x)) == 2:
            b[tuple(sorted(x))] += (-1)**sum(x)
    assert b == {(0, 1): -2}
    return 4, -2


def site_estimator():
    # Four points per axis are exact for this K=1 estimator.
    # Real and imaginary integer coordinates, no DFT divisions.
    sites = tuple(product(range(4), repeat=2))
    phase = ((1, 0), (0, -1), (-1, 0), (0, 1))
    cos, sin = (1, 0, -1, 0), (0, 1, 0, -1)

    def field(x, y, rare, t, scale):
        w = -cos[x]*sin[y]
        if rare:
            return (0, scale*w, 0)
        return (scale*cos[x], scale*cos[y]+t*w,
                scale**2*w - (t*scale//2)*cos[y])

    def rotate(p, z):
        a, b = phase[p % 4]
        r, s = z
        return a*r-b*s, a*s+b*r

    def transform(k, entries):
        out = []
        for col in range(len(entries[0])):
            w = [rotate(k[0]*x+k[1]*y, v[col])
                 for (x, y), v in zip(sites, entries)]
            out.append(tuple(map(sum, zip(*w))))
        return tuple(out)

    tests = 0
    for rare, t in ((False, 1), (False, 2), (False, 3), (True, 0)):
        u = [field(x, y, rare, t, 4) for x, y in sites]
        assert all(sum(col) == 0 for col in zip(*u))
        for k in product((-1, 0, 1), repeat=2):
            if k == (0, 0):
                continue
            # At kz=0 the projector leaves z fixed. Test directly
            # that the raw y-stress term also sums to zero.
            features = []
            for x, y, _ in u:
                a = [(x-xx, y-yy) for xx, yy, _ in u]
                features.append(((sum(p for p, _ in a), 0),
                                 (sum(q for _, q in a), 0),
                                 (0, k[1]*sum(p*q for p, q in a)),
                                 (0, k[1]*sum(p*p for p, _ in a))))
            got = transform(k, features)
            direct = transform(k, [tuple((v, 0) for v in row) for row in u])
            assert got[-1] == (0, 0)
            assert got[:-1] == tuple((len(sites)*p, len(sites)*q)
                                     for p, q in direct)
            tests += 1
    return tests


def conditioning():
    # Two-by-two covariance checks for scalar compressions of (3).
    # The perturbation lies between -eps I and eps I iff both shifted
    # diagonals and determinants are nonnegative.
    assert 2 * 16**2 * 6**2 * 2 == 36864
    eps = Q(1, 16)
    count = 0
    for a, b, c in product(range(5), range(-4, 5), range(5)):
        if a*c < b*b:
            continue
        base = c-Q(b*b, a) if a else c
        upper = c-b*b/(a+3*eps)
        if a:
            assert 0 <= upper-base <= 3*eps*c/(a+3*eps)
        else:
            assert upper == base
        for i, j, k in product(range(-2, 3), repeat=3):
            if any((2+s*i)*(2+s*k) < j*j for s in (-1, 1)):
                continue
            x, y, z = (v*eps/2 for v in (i, j, k))
            est = c+z-(b+y)**2/(a+x+2*eps)
            assert base-eps <= est <= upper+eps
            assert base-eps <= max(0, est) <= upper+eps
            count += 1
    for j in range(1, 33):
        t = p = Q(1, 2**j)
        q = 1-p
        c = q*t/(p+q*t*t)
        loss = (q*(1-t*c)**2+p*c*c)/4
        assert loss == q*p/(4*(p+q*t*t)) == q/(4*(1+q*t))
        assert Q(1, 4)-loss <= t/2
        assert (1-t*(1/t))**2 == 0
    return count


if __name__ == "__main__":
    D = distribution()
    print("Differential monomials", len(D), "three-location terms", three_points())
    W, change = check_target(D)
    print("Complex variances", *W.values(), "changes", *change.values())
    print("Exact feature budgets 2 versus 1. Polar factors", polar_recovery())
    print("Nonzero conditional Fourier tests", site_estimator())
    print("Regularized Schur inequalities", conditioning(), "rare mixtures", 32)
