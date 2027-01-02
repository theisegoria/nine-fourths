# SPDX-License-Identifier: MIT
"""Exact finite controls for ORBIT_COST.md, using only the standard library."""

from fractions import Fraction as F
from itertools import combinations, product
from math import factorial


EPS = F(1, 10**6)
T = EPS/100
V = 1+(2*T*T-T**4)/EPS**2


def radial():
    # For a circular unit-variance complex Gaussian,
    # E[(a+t g)^k (a+t conjugate(g))^k] uses j! on equal powers.
    moments = []
    for sign in (-1, 1):
        a2 = 1+sign*EPS-T*T
        w1 = a2+T*T
        w2 = a2*a2+4*T*T*a2+factorial(2)*T**4
        assert a2 > 0 and (w1-1)/EPS == sign
        assert w2-w1*w1 == 2*T*T*a2+T**4
        moments.append((w1, w2))
    r2, r4 = (sum(pair)/2 for pair in zip(*moments))
    assert r2 == 1 and (r4-1)/EPS**2 == V
    assert (r4-r2)/EPS == EPS*V
    assert V-1 < F(1, 5000)
    assert EPS**2*V/(1-F(3, 4)**2)**2 < F(1, 100)
    print("PASS radial moments, normalization and easy affine bound")


def margins():
    assert F(9, 16)*F(15, 16) > F(25, 64)
    assert F(1, 8)**2/(2*F(1, 4)**2) == F(1, 8)
    assert F(1, 4)**2/(2*F(1, 2)**2) == F(1, 8)
    assert F(99, 100)*(1-3*F(1, 8)) > F(1, 2)
    assert F(1, 2)*F(1, 8)**6/32 == F(1, 2**24)
    assert F(9, 4)*2**24*EPS**2*V < F(1, 25_000) < F(1, 25)
    checks = []
    for k in range(1, 101):
        dimension = 4*k*(2*k+1)**2
        modes = sum(1 for _ in range(k))*(2*k+1)**2
        assert dimension == 4*modes
        d = (99*dimension+99)//100
        gap = F(99*dimension, 100)-(d-1)
        assert gap >= F(1, 25)
        checks.append(gap)
    assert min(checks) == F(1, 25) and max(checks) == 1
    print("PASS small-ball margins and all dimension residues")


def mul(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def conjugate(x):
    return x[0], -x[1]


def norm2(x):
    return x[0]**2+x[1]**2


def harmonics():
    bank = list(product((-2, 0, 1), repeat=2))
    for factors in product(bank, repeat=3):
        # Integer coefficients of twice each sinusoid.
        poly = {0: (1, 0)}
        for vec in factors:
            nxt = {}
            for k, v in poly.items():
                for s, z in ((-1, vec), (1, conjugate(vec))):
                    nxt[k+s] = plus(nxt.get(k+s, (0, 0)), mul(v, z))
            poly = nxt
        assert set(poly) == {-3, -1, 1, 3}
        energy = F(norm2(poly[3])+norm2(poly[-3]), 2**6)
        assert energy == F(norm2(factors[0])*norm2(factors[1])*norm2(factors[2]), 32)
    print("PASS exact third-harmonic energy", len(bank)**3)


def site_criterion():
    # K=1, a1=0, cos a2=cos a3=-3/4.
    # Factor out sin a2=sin a3 in every summand.
    c = F(-3, 4)
    for i, j in combinations(range(3), 2):
        total = 0
        for u, v in product((-1, 0, 1), repeat=2):
            wave = (1, u, v)
            sn = u*(c if v else 1)+v*(c if u else 1)
            total -= sn*F(wave[i]*wave[j], 1+u*u+v*v)
        assert total == 0
    assert c != 1 and c != -1
    # Conjugating the moving phase at the base site preserves every
    # observation at relative phases equal to one or minus one.
    for a, b, sign in product((-1, 0, 1), (-1, 0, 1), (-1, 1)):
        initial = (sign*a, sign*b)
        for advance in ((F(3, 5), F(4, 5)), (F(5, 13), F(-12, 13))):
            assert mul(initial, advance)[0] == mul(conjugate(initial), conjugate(advance))[0]
            x0 = mul(initial, advance)
            x1 = mul(initial, conjugate(advance))
            assert x1[0]-x0[0] == 2*initial[1]*advance[1]
            assert x1[1]+x0[1] == 2*initial[1]*advance[0]
    print("PASS two-site covariance cancellation, antipodes and lag probes")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    radial()
    margins()
    harmonics()
    site_criterion()
