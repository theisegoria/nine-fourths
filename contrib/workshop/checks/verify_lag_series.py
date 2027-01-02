# SPDX-License-Identifier: Apache-2.0
"""Cross-check TIME_INCREMENT.md by expanding the passive velocity first.

Run with Python 3.9+. The reference is the adjacent verify_time_increment.py.

The production checker evolves a product by iterated Lie derivatives.
Here the state is the Taylor series of the passive velocity. Multiply
the two independently evolved factors only after solving for them.
The signed expectation is calculated with the Hermite density, without
differentiating any of those velocity monomials.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import permutations
from math import comb, factorial
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise SystemExit("Run without -O so every comparison executes.")

STEPS = (-2, -1, 1, 2)
INDEX = {s: i for i, s in enumerate(STEPS)}
ZERO = (0, 0, 0, 0)
INITIAL = (-1, 0, 1, 2)
DEGREE = 13
RHO = Fraction(3, 2)
Q = Fraction(9, 8)
EPS = Fraction(1, 256)


def determinant():
    """Read the four rows in TRANSFER_COUPLING directly.

    Key (v,w) contracts the passive pair y_v times conjugate(y_w).
    Store the two negated active indices of the density monomial.
    """
    a = [0, -1, 1, -2]
    d = [1, 0, 2, -1]
    y = [1, 0, 2, -1]
    z = [0, 1, -1, 2]
    table = defaultdict(list)
    for row in permutations(range(4)):
        p, q, r, s = row
        if not a[p] or not d[q]:
            continue
        inversions = sum(t > u for i, t in enumerate(row) for u in row[i+1:])
        assert a[p]+d[q]+y[r] == z[s]
        table[y[r], z[s]].append(((-1)**inversions, -a[p], -d[q]))
    assert sum(map(len, table.values())) == 14
    return table


DENSITY = determinant()


def append(c, s):
    i = INDEX[s]
    return c[:i]+(c[i]+1,)+c[i+1:]


def wick(c):
    """Unit-variance Gaussian moment, counts ordered -2,-1,1,2."""
    return factorial(c[0])*factorial(c[1]) if c[:2] == c[2:][::-1] else 0


@cache
def signed(c, v, w):
    # At unit variance an active derivative pair multiplies the density
    # by x_{-a} x_{-d} - 1_{a=-d}. The passive density pair acts on
    # y_v conjugate(y_w) by Kronecker substitution. Nonunit variance
    # leaves rho^(-(j-2)/2) for j active factors, applied below.
    return sum(sign*(wick(append(append(c, a), d)) - (a == -d)*wick(c))
               for sign, a, d in DENSITY[v, w])


def evolve(lower, upper):
    """Velocity derivatives after removing common passive heat.

    An order-k state has key (c,b,t) and multiplies the initial y_t,
    the active monomial of signed counts c, and the common factor
    (-i)^j lambda^(k-j) A^(k-j-b) P_1^b where j = sum(c).
    """
    interval = range(lower, upper+1)
    terms = [{r: defaultdict(int) for r in interval}]
    for r in INITIAL:
        terms[0][r][ZERO, 0, r] = 1
    for k in range(1, DEGREE+1):
        cur = {r: defaultdict(int) for r in interval}
        for r in interval:
            # Passive heat at the destination.
            for (c, b, t), val in terms[k-1][r].items():
                if val:
                    cur[r][c, b, t] -= val*(r+1)**2
                    cur[r][c, b+1, t] -= 2*(r+1)*val
            # Product rule with the explicitly solved active heat
            # x_s(tau) = exp(-lambda A s^2 tau) x_s(0).
            for s in STEPS:
                if r-s not in interval:
                    continue
                for h in range(k):
                    weight = comb(k-1, h)*(-s*s)**h
                    for (c, b, t), val in terms[k-1-h][r-s].items():
                        if val:
                            cur[r][append(c, s), b, t] += weight*val
        terms.append(cur)
    return terms


def observable(terms, r, lag):
    """Multiply Taylor series. The conjugate is frozen only for lag."""
    raw = Counter()
    for k in range(2, DEGREE+1):
        for i in ([k] if lag else range(k+1)):
            for (p, b, v), first in terms[i][r].items():
                if not first:
                    continue
                a = sum(p)
                for (q, d, w), second in terms[k-i][r].items():
                    j = a+sum(q)
                    if not second or j % 2 or j < 2:
                        continue
                    # Conjugation negates each active frequency.
                    total = (p[0]+q[3], p[1]+q[2], p[2]+q[1], p[3]+q[0])
                    value = signed(total, v, w)
                    if value:
                        raw[k, j, b+d] += (comb(k, i)*first*second*value
                                           * (-1)**(j//2+a))
    return {(k, j, b): 2*EPS*val*(Q**(j-1)-1)
            / (factorial(k)*RHO**((j-2)//2))
            for (k, j, b), val in raw.items() if val}


def check(reference, lower, upper):
    series = evolve(lower, upper)
    total = 0
    for r in range(lower, upper+1):
        for lag in ([True, False] if r in INITIAL else [False]):
            got = observable(series, r, lag)
            expected = reference(lower, upper, r, lag, DEGREE)
            # Compare as dictionaries, including the exact key set.
            if got != dict(expected):
                missing = sorted(set(expected.items()) ^ set(got.items()))
                raise AssertionError((lower, upper, r, lag, missing[:8]))
            total += len(got)
    print(f"PASS passive window [{lower},{upper}], {total} nonzero coefficients")
    return total


if __name__ == "__main__":
    path = Path(__file__).with_name("verify_time_increment.py")
    reference = run_path(str(path))["coefficients"]
    windows = ((-7, 5), (-7, 4), (-6, 4))
    count = sum(check(reference, *window) for window in windows)
    assert count == 7603
    print(f"PASS all {count} nonzero rational coefficients through degree {DEGREE}")
