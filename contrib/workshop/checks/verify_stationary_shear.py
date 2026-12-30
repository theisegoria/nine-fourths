# SPDX-License-Identifier: MIT
"""Exact finite tests for STATIONARY_SHEAR.md. Python standard library."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil, factorial, prod

if not __debug__:
    raise SystemExit("Run without -O so that verification assertions are active.")

Q, EPS = F(9, 8), F(1, 256)
DELTA = EPS * (Q - 1)
ACTIVE, PASSIVE = (-2, -1, 1, 2), (-1, 0, 1, 2)
FREQUENCIES = range(-3, 5)


def neg(k):
    return tuple(-x for x in k)


def monomial(keys):
    return tuple(sorted(keys))


def signed_symbol():
    """Expand both halves of the real determinant differential operator."""
    alpha = ((0, 0), (1, 0), (1, 1), (0, -1))
    beta = (0, 1, -1, 2)
    poly = Counter()
    for pi in permutations(range(4)):
        rows = tuple((x - beta[j], y) for (x, y), j in zip(alpha, pi))
        if (0, 0) in rows:
            continue
        sign = (-1)**sum(x > y for j, x in enumerate(pi) for y in pi[j + 1:])
        assert tuple(map(sum, zip(*rows))) == (0, 0)
        poly[monomial(rows)] += F(sign, 2)
        poly[monomial(map(neg, rows))] += F(sign, 2)
    return poly


def moments():
    poly = signed_symbol()

    def evaluate(keys):
        cnt = Counter(keys)
        d = poly[monomial(keys)] * prod(factorial(j) for j in cnt.values())
        is_paired = all(cnt[neg(k)] == j for k, j in cnt.items())
        w = prod(factorial(j) for k, j in cnt.items() if k > (0, 0)) if is_paired else 0
        return w, d

    rows = [[F(0) for _ in FREQUENCIES] for _ in range(4)]
    for i, r in enumerate(FREQUENCIES):
        if r in PASSIVE:
            # (sqrt(2) Im x_1)^2 = -(x_1-conj(x_1))^2/2.
            for s, t in product((1, -1), repeat=2):
                w, d = evaluate(((s, 0), (t, 0), (r, 1), (-r, -1)))
                rows[0][i] -= F(s*t, 2) * w
                rows[1][i] -= F(s*t, 2) * d
        for s, t in product(ACTIVE, repeat=2):
            if r-s in PASSIVE and r-t in PASSIVE:
                w, d = evaluate(((s, 0), (r-s, 1), (-t, 0), (t-r, -1)))
                rows[2][i] += w
                rows[3][i] += d
    assert rows == [
        [0, 0, 1, 1, 1, 1, 0, 0], [0, 0, 1, -1, 1, -1, 0, 0],
        [1, 2, 2, 3, 3, 2, 2, 1], [0, 0, -2, 0, 0, 2, 0, 0]]
    return rows


def minimal(groups):
    """Minimum by exact sorting, with multiplicities instead of long lists."""
    total = sum(value * mult for value, mult in groups)
    assert total in (150, 700)
    left = total * F(99, 100)
    used = 0
    for value, mult in sorted(groups, reverse=True):
        if left <= value * mult:
            d = ceil(left / value)
            assert 1 <= d <= mult and value*(d - 1) < left <= value*d
            return used + d
        used += mult
        left -= value * mult
    raise AssertionError("insufficient energy")


def budgets():
    y0, yd, z0, zd = moments()
    for j in range(40):
        n = 2**j
        m = 24*n**3
        assert 42*n*7 - n > 256*n-1 >= 5*45*n+n
        assert F(15 + 174, 4) < 64 and 64**3 * 128**2 < 2048**3
        for sigma in (1, -1):
            for base, shift, count in (
                    (y0, yd, 24 + (ceil(F(2*m, 2049)) if sigma == -1 else 0)),
                    (z0, zd, 60 + (ceil(F(n**3, 64)) if sigma == 1 else 0))):
                values = [a + sigma*DELTA*b for a, b in zip(base, shift)]
                groups = [(F(148, 12), 12)] if base is y0 else [(F(692, 48), 48)]
                for r, val in zip(FREQUENCIES, values):
                    if val:
                        multiplicity = 12 if r == -1 else 2*m
                        groups.append((val / (2*multiplicity), multiplicity))
                assert minimal(groups) == count
    return 40 * 4


def rotations():
    for perm in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            yield perm, signs


def rotate(r, p):
    perm, signs = r
    return tuple(p[i]*s for i, s in zip(perm, signs))


def frequency_pairs(n):
    active, passive = set(), set()
    for i, j, l in product(range(n), repeat=3):
        p = (42*n + 3*i, 24*n + 3*j, 9*n + 3*l)
        for r in rotations():
            if -1 in rotate(r, (1, 0, 0)):
                continue
            for s in (1, 2):
                k = rotate(r, tuple(s*a for a in p))
                active.add(max(k, neg(k)))
            for h in (-2, -1, 1, 2, 3, 4, 5):
                k = rotate(r, (h*p[0] + n, h*p[1], h*p[2]))
                assert all(k) and max(map(abs, k)) < 256*n
                passive.add(max(k, neg(k)))
    assert not (active & passive)
    assert len(active) == 2*24*n**3 and len(passive) == 7*24*n**3
    counts = Counter()
    for r in rotations():
        for h in (-2, -1, 1, 2):
            k = rotate(r, (2*n, 60*n*h, 0))
            assert k.count(0) == 1 and sorted(map(abs, k))[0:2] == [0, 2*n]
            counts[max(k, neg(k))] += 1
    assert len(counts) == 24 and set(counts.values()) == {8}
    return len(active) + len(passive) + len(counts)


def cmul(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c


def bar(z):
    return z[0], -z[1]


def mul(s, z):
    return s*z[0], s*z[1]


def add(z, w):
    return z[0]+w[0], z[1]+w[1]


def phase(k):
    return F(1-k*k, 1+k*k), F(2*k, 1+k*k)


def orientation():
    """Omit common scales. Use c/sqrt(2) for the true response."""
    x, y = {1: (1, 2), 2: (-3, 1)}, [(3, 2), (1, -1), (2, -2), (4, 1)]
    x.update({-j: bar(x[j]) for j in (1, 2)})
    imag = (0, 1)
    count = 0
    for s, h, k in product((1, -1), range(-3, 4), range(-3, 4)):
        alpha, beta = phase(h), phase(k)

        def observed(z):
            return z if s == 1 else mul(-1, bar(z))

        a = {0: (1, 0), 1: alpha, 2: cmul(alpha, alpha)}
        a[3] = cmul(alpha, a[2])
        u = observed(cmul(alpha, x[1]))
        v = observed(alpha)
        signed_speed = cmul(u, bar(v))[1]
        assert signed_speed == s*x[1][1]
        low = observed(cmul(beta, y[0]))
        assert cmul(imag, mul(signed_speed, low)) == observed(
            cmul(imag, mul(x[1][1], cmul(beta, y[0]))))
        direct, extracted = (0, 0), (0, 0)
        for j in (1, 2):
            direct = add(direct, cmul(x[-j], y[j]))
            left = observed(cmul(bar(a[j]), x[-j]))
            right = observed(cmul(cmul(a[j], beta), y[j]))
            extracted = add(extracted, cmul(left, right))
        assert cmul(imag, extracted) == observed(cmul(imag, cmul(beta, direct)))
        # Common sample with independent signs of active and carrier waves.
        for sign_p in (1, -1):
            effective = alpha if sign_p == 1 else bar(alpha)
            w, z = mul(s, effective), mul(s, cmul(effective, effective))
            assert cmul(cmul(w, w), bar(z)) == (s, 0)
            for j in (-2, -1, 1, 2):
                first = a[abs(j)] if j*sign_p > 0 else bar(a[abs(j)])
                coeff = a[abs(j)] if j*sign_p*s > 0 else bar(a[abs(j)])
                measured = cmul(imag, cmul(mul(s, first), beta if s > 0 else bar(beta)))
                expected = cmul(imag, cmul(coeff, beta))
                assert measured == (expected if s > 0 else bar(expected))
        count += 1
    return count


def work_scaling():
    """Represent q as a positive rational square for exact unit tests."""
    x = (2, -3)
    for r in (F(3, 2), F(5, 4), F(2, 3)):
        for j, k in product(range(-3, 4), repeat=2):
            y = cmul((2, 1), phase(j))
            z = mul(1/r, cmul(y, phase(k)))
            for factor in (x, (x[1], 0)):
                direct = cmul(bar(y), cmul((0, 1), cmul(factor, y)))
                scaled = cmul(bar(z), cmul((0, 1), cmul(mul(r*r, factor), z)))
                assert direct == scaled


if __name__ == "__main__":
    print("PASS determinant rows and sorted budgets", budgets())
    print("PASS distinct wave pairs", sum(frequency_pairs(n) for n in (1, 2, 4, 8)))
    print("PASS signed phase and low-carrier checks", orientation())
    work_scaling()
    print("PASS work scaling and common phase cancellation")
