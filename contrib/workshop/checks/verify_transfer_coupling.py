# SPDX-License-Identifier: MIT
"""Exact finite certificates for TRANSFER_COUPLING.md. Python standard library."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, prod

if not __debug__:
    raise SystemExit("Run without -O so that verification assertions are active.")


# A key (s,t) labels the coefficient at frequency (s,t,0). Its polarization
# is e_y for t=0, and e_z for |t|=1. Opposite keys are complex conjugates.
def bar(k):
    return (-k[0], -k[1])


alpha = [(0, 0), (1, 0), (1, 1), (0, -1)]
beta = [0, 1, -1, 2]
modes = {(s, 0) for s in (-2, -1, 1, 2)} | {
    (sign * t, sign) for sign in (1, -1) for t in (-1, 0, 1, 2)
}
table = [[(x - b, y) for b in beta] for x, y in alpha]
assert all(k == (0, 0) or k in modes for row in table for k in row)
assert set().union(*map(set, table)) == modes | {(0, 0)}
assert all(max(map(abs, k)) <= 2 for k in modes)
assert all(t == 0 or abs(t) == 1 for _, t in modes)
# The polarizations are solenoidal: e_y against (s,0,0), e_z against (s,t,0).
terms = []
for p in permutations(range(4)):
    keys = tuple(row[j] for row, j in zip(table, p))
    if (0, 0) in keys:
        continue
    sign = (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])
    assert tuple(map(sum, zip(*keys))) == (0, 0)
    terms.append((sign, keys))
assert len(terms) == 14
poly = Counter()
for sign, ks in terms:
    poly[tuple(sorted(ks))] += sign
assert poly == Counter({tuple(sorted(map(bar, ks))): v for ks, v in poly.items()})


def probe_polynomial(count):
    """Collect every coefficient using a common base 0 and count displacements.

    Monomials consist of four probe-variable labels and one integer Fourier
    pair per displacement. This checks cancellation as a formal identity
    for every continuous position and real probe, without sampling.
    """
    out = Counter()
    for sign, keys in terms:
        for picks in product(range(2 * count), repeat=4):
            freqs = [0] * (2 * count)
            eta = []
            coeff = sign
            for m, (s, t) in zip(picks, keys):
                j = m // 2
                eta.append((j, abs(t)))
                if m % 2:  # term -1 from exp(ik.h_j)-1
                    coeff *= -1
                else:
                    freqs[2 * j] += s
                    freqs[2 * j + 1] += t
            out[tuple(sorted(eta)), tuple(freqs)] += coeff
    return {k: v for k, v in out.items() if v}


assert not probe_polynomial(2)
witness = probe_polynomial(3)
assert witness
print("Formal characteristic-symbol coefficients for 2 and 3 increments:", 0, len(witness))


def deriv(ks):
    """Apply the determinant to a monomial by matching Wirtinger derivatives."""
    return poly[tuple(sorted(ks))] * prod(factorial(v) for v in Counter(ks).values())


def wick(ks):
    """Independent circular unit Gaussians, with variance 1 per complex mode."""
    cnt = Counter(ks)
    if any(cnt[k] != cnt[bar(k)] for k in cnt):
        return 0
    return prod(factorial(v) for k, v in cnt.items() if k > (0, 0))


def weight(k):
    return 2 if k[1] == 0 else -1  # degree under (x,y) -> (a^2 x, y/a)


def nterms(k):
    """Terms in the actual advective convolution, omitting the scalar i."""
    out = []
    for p, q in product(modes, repeat=2):
        if (p[0] + q[0], p[1] + q[1]) != k:
            continue
        m = q[1] if p[1] == 0 else 0
        if m:
            assert q[1] != 0  # output is e_z, unchanged by P_k
            out.append((m, (p, q)))
    return out


blocks = {k: nterms(k) for k in product(range(-2, 3), repeat=2)}
blocks = {k: terms_ for k, terms_ in blocks.items() if terms_}
assert set(blocks) == {(r, t) for r in range(-2, 3) for t in (-1, 1)}
base, shift = [], []
for k, terms_k in sorted(blocks.items()):
    for a, pair in terms_k:
        assert sum(map(weight, pair)) == 1
        if k in modes:
            assert sum(map(weight, pair + (bar(k),))) == 0  # entire complex work
    for l, terms_l in sorted(blocks.items()):
        # i and conjugate(i) cancel. Including both signs also checks E[N_k N_l].
        w = d = 0
        for (a, pair), (b, other) in product(terms_k, terms_l):
            ks = pair + tuple(map(bar, other))
            assert sum(map(weight, ks)) == 2
            w += a * b * wick(ks)
            d += a * b * deriv(ks)
        if k != l:
            assert w == d == 0
        elif k[1] == 1:
            base.append(w)
            shift.append(d)
assert base == [2, 2, 3, 3, 2]
assert shift == [0, -2, 0, 0, 2]
print("Per-mode variance at r=-2..2 and determinant response:", base, shift)


# Positive unit-shell work for an explicit field (conjugates included).
z = {(1, 0): 1, (1, 1): 1j, (2, 1): 1}
z.update({bar(k): v.conjugate() for k, v in z.items()})
transfer = {}
for k, terms_k in sorted(blocks.items()):
    nk = 1j * sum(a * z.get(p, 0) * z.get(q_, 0) for a, (p, q_) in terms_k)
    transfer[k] = (z.get(k, 0).conjugate() * nk).real
assert sum(transfer.values()) == 0
assert sum(v for k, v in transfer.items() if max(map(abs, k)) == 1) == 2


# Gaussian derivative contractions. If x rows pair, y rows are conjugates
# and vice versa. The remaining factors are squared coordinate norms.
paired = Counter()
by_x = Counter()
by_y = Counter()
for sign, (a, b, c, d) in terms:
    assert (a == bar(b)) == (c == bar(d))
    if a == bar(b):
        paired[abs(a[0]), c[0]] += sign
        by_x[abs(a[0])] += sign
        by_y[c[0]] += sign
assert paired == Counter({(1, -1): 1, (1, 0): -1, (1, 1): 1, (1, 2): -1, (2, 0): 1, (2, 1): -1})
assert not any(by_x.values())
assert by_y == Counter({-1: 1, 2: -1})
assert sum(by_x.values()) == 0  # constant term


rho, q = F(3, 2), F(9, 8)
eta, epsilon = F(1, 256), F(1, 256)
delta = epsilon * (q - 1)


def density_bound(scale):
    a, b = rho - scale**2, rho - 1 / scale
    assert a > 0 and b > 0
    return rho**6 * (2 * rho**4 * F(9, 64) / (a * b) + rho**3 * F(3, 8) / b)


g0, g1 = density_bound(F(1)), density_bound(q)
assert g0 < 94 and g1 < 137
assert 1 - eta - epsilon * (g0 + g1) > 0
print("Density-ratio bounds before and after scaling:", g0, g1)


def errors(e):
    spectrum = sorted([F(v) + e * d for v, d in zip(base, shift)] * 2, reverse=True)
    return [sum(spectrum[i:]) for i in range(len(spectrum) + 1)]


e0, e1 = errors(F(0)), errors(delta)
assert e0[0] == e1[0] == 24
assert e0[5:8] == [10, 8, 6]
assert e1[5:8] == [10 - 2 * delta, 8 - 4 * delta, 6 - 4 * delta]
threshold = 8 - 2 * delta
# Includes the optional common odd bias yielding positive mean flux.
for curve, expected in ((e0, 7), (e1, 6)):
    for theta in (0, F(1, 65536)):
        lower = (1 - theta) * (curve[expected - 1] - 24 * eta**2)
        upper = (1 - theta) * curve[expected] + 24 * theta
        assert lower > threshold >= upper
print("Minimum real directions at relative squared tolerance", threshold / 24, ":", 7, 6)


# Independent test of the three-increment reconstruction on a finite grid.
# Distinct components and an inhomogeneous law test all repeated-point slots.
grid = range(4)
samples = [
    [[(a + 1) * (t + 3) ** (j + 1) - 7 * j ** (a + 1) for j in grid] for a in grid]
    for t in (0, 2, 5)
]
for u in samples:
    for row in u:
        avg = F(sum(row), len(row))
        for j in grid:
            row[j] -= avg


def avg(gen):
    return sum(gen) / F(len(grid))


def h(x, y, z, w):
    return sum(
        (u[0][y] - u[0][x])
        * (u[1][y] - u[1][x])
        * (u[2][z] - u[2][x])
        * (u[3][w] - u[3][x])
        for u in samples
    ) / len(samples)


moment = {args: h(*args) for args in product(grid, repeat=4)}


def centered(x, y, z, w):
    def g(i, j):
        return moment[x, y, i, j]

    return (
        g(z, w)
        - avg(g(i, w) for i in grid)
        - avg(g(z, j) for j in grid)
        + avg(avg(g(i, j) for i in grid) for j in grid)
    )


for z, w in product(grid, repeat=2):
    m = [avg(centered(x, y, z, w) for y in grid) for x in grid]
    for x in grid:
        direct = sum(u[0][x] * u[1][x] * u[2][z] * u[3][w] for u in samples) / len(samples)
        assert m[x] - avg(m) / 2 == direct
print("Three-increment reconstruction on all 64 repeated-point tests: pass")


# Alternative inversion for two differences with four independently
# specified endpoints. Check the twice-inverted stress moment directly.
def averaged_pairs(x, z):
    def moment2(y, w):
        return sum(
            (u[0][y] - u[0][x])
            * (u[1][y] - u[1][x])
            * (u[2][w] - u[2][z])
            * (u[3][w] - u[3][z])
            for u in samples
        ) / len(samples)

    return avg(avg(moment2(y, w) for y in grid) for w in grid)


g2 = {(x, z): averaged_pairs(x, z) for x, z in product(grid, repeat=2)}
for x, z in product(grid, repeat=2):
    reconstructed = (
        g2[x, z]
        - avg(g2[y, z] for y in grid) / 2
        - avg(g2[x, w] for w in grid) / 2
        + avg(avg(g2[y, w] for w in grid) for y in grid) / 4
    )
    direct = sum(u[0][x] * u[1][x] * u[2][z] * u[3][z] for u in samples) / len(samples)
    assert reconstructed == direct
print("Two independently based increments on all 16 stress covariance tests: pass")
