# SPDX-License-Identifier: MIT
"""Exact finite certificates for EVOLVING_COST.md. Python standard library."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, prod

if not __debug__:
    raise SystemExit("Use normal Python mode with verification assertions enabled.")

BETA = (0, 1, -1, 2)
ACTIVE = (-2, -1, 1, 2)
TAU = F(1, 200)
ETA = F(1, 2**24)
E = F(1, 6)
Q = F(16)
NORM = 1 + 18 * E**2
DMAX = F(1, 10**7)


def determinant():
    """Terms (sign, x-index, x-index, y-index, conjugate y-index)."""
    out = []
    for p in permutations(range(4)):
        if p[0] == 0 or p[1] == 1:
            continue
        sign = (-1)**sum(i > j for r, i in enumerate(p) for j in p[r + 1 :])
        a, d, v, w = -BETA[p[0]], 1-BETA[p[1]], 1-BETA[p[2]], BETA[p[3]]
        assert a + d + v - w == 0
        out.append((sign, a, d, v, w))
    assert len(out) == 14
    return out


TERMS = determinant()


def gaussian_weight():
    """Apply each Wirtinger monomial to unit Gaussian density, divide by it."""
    poly = Counter()
    for sign, a, d, v, w in TERMS:
        xs = tuple(sorted((-a, -d)))
        poly[xs, (w,), (v,)] += sign
        assert (a == -d) == (v == w)
        if a == -d:
            poly[(), (w,), (v,)] -= sign
            poly[xs, (), ()] -= sign
            poly[(), (), ()] += sign
    out = [(c, x, y, z) for (x, y, z), c in poly.items() if c]
    assert len(out) == 16
    for c, x, y, z in out:
        assert c == poly[tuple(sorted(-s for s in x)), z, y]
    return out


def moment(xs, ys, zs):
    """Independent circular Gaussian moment of x_xs y_ys conjugate(y_zs)."""
    count = Counter(xs)
    if count[1] != count[-1] or count[2] != count[-2] or Counter(ys) != Counter(zs):
        return 0
    return factorial(count[1]) * factorial(count[2]) * prod(
        factorial(j) for j in Counter(ys).values()
    )


def average(left, right):
    return sum(
        c*d*moment(x+u, y+v, z+w)
        for c, x, y, z in left for d, u, v, w in right
    )


def multiply(left, right):
    return [
        (c*d, x+u, y+v, z+w)
        for c, x, y, z in left for d, u, v, w in right
    ]


ONE = [(1, (), (), ())]
G = gaussian_weight()
G2 = multiply(G, G)


def row(poly):
    return tuple(average(p, poly) for p in (ONE, G, G2))


def mixed(values, j):
    """Midpoint and signed shift for f(S_a z)=a^(j-1) f(z), before η."""
    g0, g1, g2 = values
    base = (g0 + E**2*g2) * (1 + Q**(1-j)) / (2*NORM)
    shift = E * g1 * (1 - Q**(1-j)) / NORM
    return base, shift


def gaussian_tables():
    a = [(1, (s, -s), (), ()) for s in (1, 2)]
    c = [(1, (), (s,), (s,)) for s in BETA]
    assert row(ONE) == (1, 0, 18)
    assert row(a) == (2, 0, 72)
    assert row(c) == (4, 0, 108)
    assert NORM == F(3, 2)
    assert mixed(row(a), 3)[0] <= 3
    assert 2 * mixed(row(c), 0)[0] < 81
    modes = []
    total = []
    for r in range(-3, 5):
        pairs = [(s, v) for s, v in product(ACTIVE, BETA) if s+v == r]
        power = [
            (1, (s, -d), (v,), (w,)) for (s, v), (d, w) in product(pairs, repeat=2)
        ]
        total += power
        modes.append(row(power))
        base, shift = mixed(modes[-1], 2)
        assert base + abs(shift) < 3
    assert [t[0] for t in modes] == [1, 2, 2, 3, 3, 2, 2, 1]
    assert [t[1] for t in modes] == [0, 0, -2, 0, 0, 2, 0, 0]
    assert [t[2] for t in modes] == [36, 106, 112, 122, 122, 112, 106, 36]
    rows = [row(total), row(multiply(a, total)), row(multiply(a, multiply(a, total)))]
    assert rows == [(16, 0, 752), (48, 0, 3776), (192, 0, 22816)]
    t = 2 * mixed(rows[0], 2)[0]
    low, signed = (2*z for z in mixed(modes[2], 2))
    assert (t, low, signed) == (F(1411, 54), F(391, 108), -F(5, 12))
    # Check both the square-weighted and ordinary Gaussian terms.
    assert 16 * max(mixed(rows[1], 4)[0], rows[1][0]) < 29**2
    assert 128 * max(mixed(rows[2], 6)[0], rows[2][0]) < 200**2
    assert 32 - t < 10
    assert max(abs(4 - low - signed), abs(4 - low + signed)) < 10
    print("Gaussian rows, plus/minus scaling and moment bounds: pass")
    return t, low


def margins(t, low):
    # Accuracy branch, dyadic completion and original-pair estimates.
    reserve = 100*(t-low)/4 - t/4
    assert reserve == F(120139, 216)
    assert 8 * reserve < 4500
    assert F(1, 8) * (F(1, 4) + 8*reserve) < 570
    assert (128+16)*32 + 570 + 4 < 8192
    assert 128**2 < 32**3
    assert (8 * 4 * 3)**3 * F(1, 2**26)**4 < DMAX**3
    assert 4**2 * 1384 < 160**2
    assert 6144 == 2 * 8**2 * factorial(3) * 8
    assert 196608 == 2 * 8**3 * factorial(4) * 8
    assert 6144//4 + 160*692 + 4*DMAX < 336**2
    assert 196608//4 + 160**2*692 + 16*DMAX < 4300**2
    s0 = F(1, 20000)
    assert 336**2 + 2*27*2150 + 2150**2*s0**2 < 240000
    assert F(23, 10)**2 > 5+DMAX
    assert (F(23, 10)+504*s0+F(1, 4))**2 < F(99, 10000)*(700-240000*s0**2)
    # Strengthened pair and current-state affine correction.
    r = 2200*TAU**2 + 300*ETA*TAU
    assert 30**2 + 2*6*100 < 2200
    assert 30*9 + 27 < 300
    assert 2**2 * 32 * 384 < 300**2
    assert 29 + 100*TAU < 30
    cost = (300*TAU + 24*ETA)**2 / 256
    base = t/4 + reserve
    assert F(29**2, 4) + reserve + 4*DMAX < 28**2
    assert 10000 + reserve + 16*DMAX < 104**2
    assert 28**2 + 2*24*52 + 52**2*TAU**2 < 3400
    assert base + DMAX + 10*ETA < 24**2
    drift = 3400*TAU**2 + 10*ETA
    hard = (t-low+F(5, 12)-F(3, 32)-r)/4 - cost - 10*ETA
    easy = (t-low-F(5, 12)+r)/4 + 29**2*TAU**2/4 + reserve*TAU**2 + 4*DMAX + 10*ETA
    easy_margin = F(99, 10000)*(base-drift) - easy
    hard_margin = hard - F(101, 10000)*(base+DMAX+drift)
    assert easy_margin > F(14, 1000)
    assert hard_margin > F(1, 1000)
    print("Original affine predictor and strengthened margins:", float(easy_margin), float(hard_margin))


def work_series(k):
    """Order k of real modal work, with the i^(k+1) factor removed.

    At r=-2 the passive initial coefficient is zero. Use
    w=-(1/2)d|y|²/dτ and the exponential Taylor series.
    """
    out = Counter()

    def passive(j):
        terms = Counter()
        for x in product(ACTIVE, repeat=j):
            v = -2 - sum(x)
            if v in BETA:
                terms[tuple(sorted(x)), v] += 1
        return terms

    for h in range(1, k+1):
        for (x, y), a in passive(h).items():
            for (v, z), b in passive(k+1-h).items():
                coeff = F(-(k+1)*(-1)**h*a*b, 2*factorial(h)*factorial(k+1-h))
                out[tuple(sorted(x+tuple(-i for i in v))), y, z] += coeff
    return [(c, x, (y,), (z,)) for (x, y, z), c in out.items() if c]


def work_gap():
    w = {k: work_series(k) for k in range(1, 4)}
    for j, target in ((2, 4), (4, -F(269, 4))):
        value = (-1)**((j+2)//2) * sum(
            average(G, multiply(w[h], w[j-h])) for h in range(1, j)
        )
        assert value == target
    # Absolute Taylor bound of order six after division by τ².
    k = 6
    square = 18 * 4**4 * factorial(4) * 4**(k+2) * prod(range(1, 2*k+4, 2))
    assert (F(4**k, factorial(k)) * TAU**(k-2))**2 * square < F(44, 100)**2
    # Successive ratios are at most 64 τ² (2k+7)/((k+1)(k+2)).
    assert 64 * TAU**2 * F(19, 56) < F(1, 100)
    tail = F(44, 100) * F(100, 99)
    difference = 4*(1-Q**-2) - F(269, 4)*TAU**2 - tail
    assert E*(1-ETA)/(2*NORM)*difference > F(19, 100)
    lag_mid = E*(1-ETA)/(2*NORM)
    assert lag_mid * (1-2*TAU**2-1/Q) > F(1, 20)
    assert F(127, 65) > F(22, 7)/2 and F(136, 65) < 3
    assert 1 - F(1, 2*65**2) > F(1, 2)
    print("Squared-work and sign-resolved lag certificates: pass")


def test_symbols():
    """Unrestricted complex passive probes at three sites and two X differences."""
    symbol = Counter()
    for sign, a, d, v, w in TERMS:
        for i, j in product((1, 2), repeat=2):
            for m, n in product(range(3), repeat=2):
                for i0, j0 in product((0, i), (0, j)):
                    c = sign * (-1 if i0 else 1) * (-1 if j0 else 1)
                    k = Counter()
                    for site, freq in ((i0, a), (j0, d), (m, v), (n, -w)):
                        k[site] += freq
                    symbol[min(i, j), max(i, j), m, n, k[1], k[2]] += c
    assert not any(symbol.values())
    # One unrestricted active value and one complex passive value at one site.
    assert sum(s for s, *_ in TERMS) == 0
    lag = {r: -sum(s for s, a, d, v, w in TERMS if w == r) for r in BETA}
    assert lag == {-1: 1, 0: 0, 1: 0, 2: -1}
    print("Three-site and one-point symbols: pass")


def labels(n):
    """Every unoriented wave up to signed coordinate permutation."""
    active, old, new, fresh = set(), set(), set(), set()
    for i, j, k in product(range(n), repeat=3):
        p = (42*n+3*i, 24*n+3*j, 9*n+3*k)
        for s in (1, 2):
            a = tuple(s*x for x in p)
            assert a not in active and a[0] % 3 == 0
            active.add(a)
        for h in range(-6, 7):
            if not h:
                continue
            v = tuple(sorted(map(abs, (h*p[0]+n, h*p[1], h*p[2])), reverse=True))
            assert v[0] > v[1] > v[2] > 0 and v[0] % 3 != 0
            if -2 <= h <= 5:
                assert v not in old
                old.add(v)
                if h-1 in (-3, -2, 3, 4):
                    fresh.add(v)
            else:
                new.add(v)
        assert min(abs(h*p[0]+n) for h in (7, -7)) > 256*n
    assert len(old) == 7*n**3 and len(fresh) == 4*n**3
    assert not old & new and not active & (old | new)
    print(f"n={n}, old labels excluding common axis={len(old)}, fresh={len(fresh)}")


def common_circuit():
    """Check both signed output formulas on the two occupied axis configurations."""
    values = (1, 1j, 2-3j, -3-4j)
    for x, y in product(values, repeat=2):
        for a, b, c, d in ((x, y, 0, 0), (0, 0, x, y)):
            u, v = a + 1j*c, b - 1j*d
            assert u*v == a*b + c*d
            assert -u*v.conjugate() == -a*b.conjugate() + c*d.conjugate()
    assert 3*4 + 3*2*2*3 == 48
    print("Real circuit sign combinations and product count: pass")


if __name__ == "__main__":
    margins(*gaussian_tables())
    test_symbols()
    work_gap()
    common_circuit()
    for size in (1, 2, 4, 8, 16):
        labels(size)
