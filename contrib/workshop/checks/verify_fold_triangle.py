"""Exact finite regressions for FoldTriangle.lean, using Python 3.10+.

Use two prime coordinates. The clock reads the first, and only the first.
For the finite grid use a primitive 17th root in each coordinate. Every
integrand here has coordinate degrees strictly below 17 in absolute value,
so this grid integrates each Laurent monomial exactly. No orbit is sampled.
"""
from collections import Counter
from fractions import Fraction
from itertools import product

ORDER = 17
ZERO = (0, 0)
HALF = Fraction(1, 2)


def edges(u, v):
    return [((i, j), (x-a, y-b)) for i, (x, y) in enumerate(u)
            for j, (a, b) in enumerate(v)]


def off_wire(u, v, w):
    """Compute all non-wire products from their three edge exponents."""
    bad = set()
    for (a, f), (b, g), (c, h) in product(edges(u, v), edges(v, w), edges(w, u)):
        gap = (f[0]+g[0]+h[0], f[1]+g[1]+h[1])
        if a[1] == b[0] and b[1] == c[0] and c[1] == a[0]:
            assert gap == ZERO
        else:
            bad.add(gap)
    return bad


def grid(gap, m):
    """Evaluate the weighted coefficient with bump 1 + cos(m*theta).

    Use m=0 for the uniform clock. Double every weight to clear fractions.
    A complete sum of 17th roots vanishes. Count exponents modulo 17 and
    remove equally many copies of each root before taking the ratio.
    """
    x, y = gap
    assert abs(x)+m < ORDER and abs(y) < ORDER

    def total(k, l):
        counts = Counter()
        for i, j in product(range(ORDER), repeat=2):
            phase = k*i + l*j
            for shift in (0, 0, m*i, -m*i):
                counts[(phase+shift) % ORDER] += 1
        assert len({counts[i] for i in range(1, ORDER)}) == 1
        return counts[0] - counts[1]

    den = total(0, 0)
    assert den == (4 if m == 0 else 2)*ORDER**2
    return Fraction(total(x, y), den)


def check():
    # A non-constant clock creates an off-wire term for a uniform-exact family.
    u, v, w = [(ZERO, p) for p in [(1, 0), (0, 1), (0, 2)]]
    example = off_wire(u, v, w)
    assert ZERO not in example and (1, 0) in example
    assert grid((1, 0), 0) == 0 and grid((1, 0), 1) == HALF
    assert grid((1, 0), 2) == 0  # the quantifier over clocks matters
    assert grid(ZERO, 1) == 1

    # Each binary family begins at the zero frequency. Its second frequency
    # lies in {-1,0,1} x {0,1,2,3,4}. The maximum absolute gap is (3,12).
    choices = [(ZERO, p) for p in product(range(-1, 2), range(5))]
    coeffs = {(x, y): tuple(grid((x, y), m) for m in range(4))
              for x, y in product(range(-3, 4), range(-12, 13))}
    for (x, y), values in coeffs.items():
        assert values[0] == int((x, y) == ZERO)
        for m in range(1, 4):
            expected = 1 if (x, y) == ZERO else HALF if y == 0 and abs(x) == m else 0
            assert values[m] == expected

    counts = Counter()
    for u, v, w in product(choices, repeat=3):
        gaps = off_wire(u, v, w)
        projected = {i+j+k for (_, i), (_, j), (_, k) in product(u, v, w)}
        robust = all(not any(coeffs[h]) for h in gaps)
        assert robust == (len(projected) == 8)
        if robust:
            counts["all clocks"] += 1
        elif ZERO in gaps:
            counts["exact collision"] += 1
        else:
            assert any(HALF in coeffs[h] for h in gaps)
            counts["some clock fails"] += 1
    assert sum(counts.values()) == 3375 and len(counts) == 3
    print("Grid coefficients", 4*len(coeffs))
    print("All clocks", counts["all clocks"])
    print("Uniform passes, some clock fails", counts["some clock fails"])
    print("Exact collision", counts["exact collision"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions")
    check()
