"""Check the prime-character triangle criterion by integer Laurent coefficients.

Use a single prime coordinate with integer exponents. The Haar constant term
is the coefficient left after multiplying the three edge monomials. No Lean,
floating-point quadrature or randomized samples. Requires Python 3.10+.
"""
from itertools import product


def support(u, v, w):
    """Return the surviving entries without testing label equalities."""
    n = len(u)
    assert len(v) == len(w) == n
    edges = list(product(range(n), repeat=2))
    ab, bc, ca = (
        [(edge, x[edge[0]] - y[edge[1]]) for edge in edges]
        for x, y in ((u, v), (v, w), (w, u))
    )
    return {(a, b, c) for (a, f), (b, g), (c, h) in product(ab, bc, ca)
            if f + g + h == 0}


def check(u, v, w):
    n = len(u)
    wire = {((i, j), (j, k), (k, i)) for i, j, k in product(range(n), repeat=3)}
    surviving = support(u, v, w)
    sums = {a + b + c for a, b, c in product(u, v, w)}
    assert wire <= surviving
    assert (wire == surviving) == (len(sums) == n**3)
    return len(surviving - wire)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions execute")
    families = list(product(range(-2, 3), repeat=2))
    good = sum(check(u, v, w) == 0 for u, v, w in product(families, repeat=3))
    print(f"binary families checked={len(families)**3}, exact={good}")
    for n in range(7):
        u = tuple(n*n*i for i in range(n))
        v = tuple(n*j for j in range(n))
        w = tuple(range(n))
        assert check(u, v, w) == 0
        extra = check(u, u, w)
        assert (extra > 0) == (n >= 2)
        print(f"n={n} radix extras=0, repeated-family extras={extra}")
