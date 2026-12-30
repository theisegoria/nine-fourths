# SPDX-License-Identifier: MIT
"""Exact controls for STATIONARY_FILTER.md. Standard library only."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil, factorial
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise SystemExit("Run with assertions enabled")

haar = run_path(str(Path(__file__).with_name("verify_haar_gap.py")))
shear = run_path(str(Path(__file__).with_name("verify_stationary_shear.py")))
SIGNS = (1, -1)
ARMS = ((F(1), F(1)), (F(1, 16), F(4)))
Y = {1: [99, 54, 99, 54], -1: [54, 99, 54, 99]}
Z = {1: [34, 102, 74, 102, 102, 164, 102, 34],
     -1: [34, 102, 164, 102, 102, 74, 102, 34]}


def actual():
    """Compute E[2 (Im x_1)^2 |y_r|^2] by two independent methods."""
    moment, conj = haar["moment"], haar["conj"]
    square, mul, norm = haar["square"], haar["mul"], haar["norm"]
    x = [(1, 0), (0, 2)]
    result = {}
    for rho in SIGNS:
        w = haar["rotation"](rho)
        x1 = Counter()
        for i in x:
            x1.update(w[i])
        im = {m: z.imag for m, z in x1.items() if z.imag}
        values = []
        for r, j in enumerate((3, 1, 0, 2), start=-1):
            y = (2, j)
            assert 1 - haar["BETA"][j] == r
            paired = sum(moment([s, conj(t), y, conj(y)], rho)
                         for s, t in product(x, repeat=2))
            other = sum(moment([s, t, y, conj(y)], rho)
                        for s, t in product(x, repeat=2))
            # The quaternion expansion takes Im first, so does not
            # require the cancellation of "other" to be assumed.
            exact = 2 * norm(square(mul(im, w[y])))
            assert other == 0 and paired == exact
            assert exact == F(1, 8) + rho * (-1)**(r+1) * F(1, 24)
            values.append(exact)
        result[rho] = values
    return result


def signed():
    """The two signed symbols in FilterReversal, kept as sparse rows."""
    y, z = Counter(), Counter()
    for perm in permutations(haar["BETA"]):
        i, j, k, l = perm
        weight = haar["sign"]([haar["BETA"].index(t) for t in perm])
        assert i + j + k + l == 2
        if abs(i) == 1 and 1-j == i and 1-k == l:
            y[1-k] += weight
        if i and j != 1:
            z[1-i-k] += weight
            z[2-j-k] += weight
    assert y == {-1: 1, 0: -1, 1: 1, 2: -1}
    assert {i: z[i] for i in z if z[i]} == {-1: -2, 2: 2}
    assert sum(y.values()) == sum(z.values()) == 0


def powers():
    for a, b in ARMS:
        assert a*b*b == 1
    for inputs, expected in ((actual(), Y), (haar["table"](), Z)):
        for sigma in SIGNS:
            row = [sum(F(4608, 8) * (a*b)**2 * inputs[sigma*s][j]
                       for (a, b), s in zip(ARMS, SIGNS))
                   for j in range(len(inputs[sigma]))]
            assert row == expected[sigma]
    signed()
    print("PASS two fourth-moment derivations for Y and Z, signed symbols and arm weights")


def masks():
    # Disjoint arcs and no alias into the requested window. For
    # larger harmonic indices the same estimate is monotone.
    assert F(1, 4) + F(1, 100) < F(1, 3)
    assert min(abs(13*m + h) for m in (-1, 1) for h in range(-3, 4)) > 6
    assert 7*42 - 1 > 256 > 5*45 + 1
    # Factor twice the right vector using z = exp(i xi/2).
    # All coefficients are Gaussian integers.
    d = [2*(2-j) for j in haar["BETA"]]
    for k, m in ((0, 1), (2, 3)):
        assert (d[k], d[k+1]) == (3+m, 3-m)
        for z in (1, 1j, -1, -1j, 1+1j, -2+1j):
            # Compare with the half-angle expansion after collecting
            # nonnegative powers, without assuming that z has unit norm.
            pair = (z**d[k] + z**d[k+1], -1j*(z**d[k] - z**d[k+1]))
            assert pair == (z**(3+m) + z**(3-m), -1j*(z**(3+m) - z**(3-m)))
    # On unit phases any complex linear probe of the passive value
    # is rank one in real O coordinates. Rational unit-circle samples.
    for j in range(-6, 7):
        z = shear["phase"](j)
        z3 = shear["cmul"](z, shear["cmul"](z, z))
        right = z + z3
        assert sum(v*v for v in right) == 2
        for f in ((2, -3), (-1, 5), (0, 0)):
            u, v = shear["cmul"](f, z3)
            rows = [[w*t for t in right] for w in (u, -v)]
            for h, k in product(range(4), repeat=2):
                assert rows[0][h]*rows[1][k] == rows[0][k]*rows[1][h]
    haar["observation"]()
    print("PASS disjoint masks, Fourier window, right factors and projected test determinants")


def energy():
    # Normalize measured kinetic energy by n^(-2/3).
    d2, c2 = F(51, 4), 20
    assert F(4608, 4)*2*c2 == 46080
    assert F(4608, 4)*8*d2 == 117504
    cap = sum((5*a*a*F(3, 4) + 1 + b*b)/8 for a, b in ARMS)
    cap += (2*d2/4 + 1)/4
    assert cap < 5 and 128**2 < 32**3 and 256 - 32*5 == 96
    assert 1 + F(45**2, 24**2 + 9**2) < 5


def min_width(groups, eps):
    """Sort the entire discrete spectrum with compressed multiplicities."""
    total = sum(x*m for x, m in groups)
    missing = (1-eps)*total
    used = 0
    for x, m in sorted(groups, reverse=True):
        if missing <= x*m:
            k = ceil(missing/x)
            assert 1 <= k <= m and (k-1)*x < missing <= k*x
            return used + k
        used += m
        missing -= x*m
    raise AssertionError("not enough energy")


def widths():
    count = 0
    for j in range(40):
        m = 24*(2**j)**3
        for typ, sigma, cal in product(("Y", "Z"), SIGNS, (False, True)):
            if typ == "Y":
                raw, carrier, extra, common = Y[sigma], 0, 46080, 12
                hard = sigma == -1
                want = (24+ceil(F(103*m, 275)) if hard else 21) if cal else (
                    12+ceil(F(8*m, 55)) if hard else 8)
                total, a, peak = 612, (108 if hard else 198), 99
            else:
                raw, carrier, extra, common = Z[sigma], 2, 117504, 48
                hard = sigma == 1
                want = (60+ceil(F(2267*m, 4100)) if hard else 57) if cal else (
                    12+ceil(F(172*m, 205)) if hard else 11)
                total, a, peak = 1428, (148 if hard else 328), (164 if hard else 102)
            groups = [(F(2*p, k), k) for i, p in enumerate(raw)
                      for k in (12 if i == carrier else 2*m,)]
            assert 2*sum(raw) == total and groups[carrier] == (F(a, 12), 12)
            assert max(t for t, k in groups if k > 12) == F(peak, m) < F(a, 12)
            if cal:
                lo, eps, hi = F(94, 10000), F(1, 100), F(105, 10000)
                assert F(extra, common) > max(hi*(total+extra), F(a, 12))
                groups.append((F(extra, common), common))
            else:
                lo, eps, hi = F(78, 100), F(4, 5), F(4, 5)
                common = extra = 0
            assert min_width(groups, eps) == want
            if hard:
                assert total-a - F(peak, 8) > hi*(total+extra)
                assert min_width(groups, hi) > common+12+m//8
                assert min_width(groups, lo) <= common+12+2*m
            else:
                assert total-a < lo*(total+extra)
                assert min_width(groups, lo) <= common+12
            count += 1
    print("PASS sorted spectra, both rounding regimes and interval endpoints", count)


def lag():
    # Use pi < 22/7, monotonicity and the cosine Taylor lower bound.
    pi = F(22, 7)
    low = lambda x: 1-x*x/2
    assert (2 + low(pi/128))/3 > F(11, 12)
    assert 3*43 > 128 and F(1+4, 6) == F(5, 6)
    x = 91*pi/128
    assert sum((-1)**k * x**(2*k)/factorial(2*k) for k in range(4)) > -F(3, 4)
    assert 54 < 64 and low(24*pi/128) > F(3, 4)
    assert 3*42+1 >= 128-8 and 3*45+1 <= 128+8
    assert 64 <= 3*24 < 3*27 < 128 and (1-low(pi/16))/3 < F(1, 24)
    contrast = F(11, 12)-F(5, 6)-F(1, 24)
    assert contrast == F(1, 24)
    coeff = [2*(u-v) for u, v in zip(Y[1], Y[-1])]
    assert coeff == [90, -90, 90, -90] and sum(coeff) == 0
    assert F(90, 4608)*contrast - F(8, 12)*F(2*612, 4608)/32**2 > F(1, 2000)
    print("PASS lag contrast, fourth-order remainder and zero-displacement control")


if __name__ == "__main__":
    powers()
    masks()
    energy()
    widths()
    lag()
    print("PASS distinct mode pairs", sum(shear["frequency_pairs"](n) for n in (1, 2, 4, 8)))
    print("PASS signed phase and decoder cases", shear["orientation"]())
