"""Exact cyclic quadrature regression for the paired triangle. Python 3.10+.

Compute the product of the three edge characters as a polynomial in a
primitive m-th root of unity. Test equality after reducing by the cyclotomic
polynomial. No floating point, symbolic libraries or divisibility oracle.
"""
from functools import cache
from itertools import product


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def divide(p, q):
    assert q[-1] == 1
    r = trim(list(p))
    d = [0] * max(0, len(r) - len(q) + 1)
    while len(r) >= len(q):
        k = len(r) - len(q)
        d[k] = r[-1]
        for i, a in enumerate(q):
            r[i + k] -= a * d[k]
        trim(r)
    return d, r


@cache
def phi(m):
    p = [-1] + [0] * (m - 1) + [1]
    for d in range(1, m):
        if m % d == 0:
            p, rem = divide(p, phi(d))
            assert not rem
    return tuple(p)


@cache
def average(m, frequency):
    p = [0] * m
    for x in range(m):
        p[x * frequency % m] += 1
    _, rem = divide(p, phi(m))
    assert rem in ([], [m])
    return int(bool(rem))


def check(n, m):
    edges = list(product(range(n), repeat=2))
    extra = 0
    for (i, j), (s, k), (t, r) in product(edges, repeat=3):
        # u(i) conj(v(j)), v(s) conj(z(k)), z(t) conj(u(r))
        freq = (n*n*i - n*j) + (n*s - k) + (t - n*n*r)
        actual = average(m, freq)
        goal = int((j, k, r) == (s, t, i))
        assert actual >= goal
        extra += actual - goal
    assert (extra == 0) == (n**3 <= m)
    return extra


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    for n in range(6):
        counts = [check(n, m) for m in range(1, n**3 + 4)]
        first = counts.index(0) + 1
        print(f"n={n} grids={len(counts)} first exact positive grid={first}")
        if n >= 2:
            assert counts[n**3 - 2] == 2
