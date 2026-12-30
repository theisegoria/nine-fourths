# SPDX-License-Identifier: MIT
"""Finite arithmetic checks for LAG_DETECTION. No simulation or dependencies."""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def constants():
    # Input density envelope and force-free amplitude bound.
    assert F(767637, 8192) + F(15411789, 112640) < 231
    assert 1 - F(231, 256) - F(1, 2**24) > F(24, 256)
    assert 1 + F(231, 256) + F(1, 2**24) < 2
    assert (7**2-10-13)**2 > 4*10*13 and 7**2 > 10+13
    assert F(2)/F(24, 256) == F(64, 3) < F(8, 3)**4
    # Gamma(6,1) moments by integration of r^m exp(-c r).
    def moment(power, rate=1):
        return F(factorial(5+power), factorial(5)) / rate**(6+power)
    assert (moment(1), moment(2), moment(1, F(1, 2))) == (6, 42, 768)
    assert 196 * 2 * moment(1) / 2 == 1176
    # Binary lower bounds at the worst endpoint. For smaller alpha,
    # (1-alpha)^2/alpha grows and alpha^(4/5)*(1-alpha) shrinks.
    alpha = F(1, 4)
    assert (1-alpha)**2 >= alpha
    assert 4**5 * alpha**4 * (1-alpha)**5 <= 1
    # The signed energy and lag bounds from TIME_INCREMENT (5).
    q, rho, eps = F(9, 8), F(3, 2), F(1, 256)
    euler = 4 * F(3, 4) * 2*eps*(q-1-2*q**3/(100*rho))
    galerkin = 4 * F(99, 100) * (F(3, 4096)-F(1, 10000))-F(2, 10**8)
    assert min(euler, galerkin) / 4 > F(1, 2000)
    print("Signal, likelihood, moment and binary risk constants passed")


def designs():
    M = 42*28**4
    checks = 0
    for tau, var in product([F(1, j) for j in (10, 25, 128, 2**16)],
                            [F(j, 10) for j in range(81)] + [F(2**k) for k in (12, 52, 128)]):
        # var = scaled sensor variance, g = signed gap lower bound.
        g = tau**2/2000
        optimal = max(1, -(-var.numerator // var.denominator))
        for r in (1, 2, 3, 7, 16, 256, optimal):
            a2 = min(1, 6*g/M, r/var if var else 1)
            assert -a2*g/2 + a2**2*M/24 <= -a2*g/4
            assert a2*var/r <= 1
            b = a2*g/12
            assert 2 * (b/2)**2 / 6**2 == 2 * b**2 / 12**2 == b**2/72
            assert (1/a2)**2 <= (M/(6*g))**2*(1+(var/r)**2)
            if r == optimal:
                assert 2*r * (1+(var/r)**2) <= 4*(1+var)
            checks += 1
    print("Averaging, Taylor, testing and repetition margins", checks)


def martingale():
    # For l readings with maximal squared shift u, every Taylor
    # coefficient in sum_{j=1}^l [exp(ju)-exp((j-1)u)-u]
    # is that of exp(lu)-1-lu. Check using the separate conditional
    # variances for the nonlinear innovation and the linear remainder.
    checks = 0
    for l, k in product(range(1, 25), range(1, 20)):
        total = 0
        for i in range(l):
            innovation = sum(comb(k, j)*i**(k-j) for j in range(2, k+1))
            linear = k*i**(k-1) if k > 1 else 0
            total += innovation + linear
        assert total == (l**k if k > 1 else 0)
        checks += 1
    print("Martingale variance coefficients through degree 19", checks)


def mixture():
    # Independent discrete signals (unequal laws of W, each centered).
    # Cross-check the Gaussian-overlap formula in two ways, expanding
    # dot products versus squaring each difference of tensor moments.
    mu = [((2, -1), F(1, 3)), ((-1, 2), F(1, 3)), ((-1, -1), F(1, 3)),
          ((0, 1), -F(1, 2)), ((0, -1), -F(1, 2))]
    coeffs = []
    for k in range(15):
        gaussian = sum(p*q*(x*u+y*v)**k for (x, y), p in mu
                       for (u, v), q in mu) / factorial(k)
        tensor = sum(sum(p*x**a*y**(k-a) for (x, y), p in mu)**2 /
                     (factorial(a)*factorial(k-a)) for a in range(k+1))
        assert gaussian == tensor >= 0
        coeffs.append(tensor)
    # Coefficients of (1/lambda^2)^k. The first two orders cancel.
    assert coeffs[:3] == [0, 0, F(7, 2)]
    print("Two independent Gaussian-overlap expansions", coeffs[:3])


if __name__ == "__main__":
    constants()
    designs()
    martingale()
    mixture()
