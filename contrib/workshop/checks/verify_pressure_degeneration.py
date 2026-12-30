# SPDX-License-Identifier: MIT
"""Finite checks for PRESSURE_DEGENERATION.md. Standard library only."""

from fractions import Fraction as F
from itertools import product
from math import isqrt, prod


if not __debug__:
    raise SystemExit("Enable assertions.")


def lagrange(x, values):
    return sum(y * prod(F(x-j, i-j) for j in values if j != i)
               for i, y in values.items())


def test_circuit(m):
    """Rational model with distinct nonzero product squares.

    Enumerate both signs of each marker and check the raw off-slice
    readouts, every intermediate gate, and every limiting column.
    """
    n = m*m
    d = n*m
    sites = range(m)
    # (1,...,m) and powers of m+1 give distinct products by unique
    # extraction of the highest dividing power of m+1.
    squares = {(i+1)**2 * (m+1)**(2*j) for i, j in product(sites, repeat=2)}
    assert len(squares) == n and min(squares) == 1
    ratio = max(squares)+1
    given = {i: ratio**(i-1) for i in sites if i != 0}
    g = [lagrange(i, given) for i in sites]
    assert g[0] != 0
    # Leading interpolation coefficient.
    assert sum(F(y, prod(i-j for j in given if i != j))
               for i, y in given.items()) != 0
    slices = (range(1, m), (0, 1))
    interpolants = [
        [lagrange(i, {j: j*g[j] for j in subset}) for i in sites]
        for subset in slices
    ]
    trials = 0
    for i, j, c in product(sites, repeat=3):
        for e, f in product((-1, 1), repeat=2):
            a, b = e*(i+1), f*(m+1)**j
            p = a*b
            h = p*p*g[c]
            for delta in (F(1, 9), F(-1, 137)):
                initial = [p*c**r for r in range(m-1)]
                r = (p*g[c]) * (c + delta*p)
                assert r - p*c*g[c] == delta*h
                count = len(initial)+1
                for idx, steps in enumerate(((m-1)*(n-1), n-1)):
                    seed = p*c if idx == 0 else p*prod(c-k for k in range(2, m))
                    read = (r - p*interpolants[idx][c])/delta
                    if c in slices[idx]:
                        assert read == h
                    else:
                        assert seed == 0
                    observed = target = seed
                    for _ in range(steps):
                        observed *= read
                        target *= h
                        assert observed == target
                        count += 1
                assert count == d
                trials += 1
    print("PASS exact perturbed gates m =", m, "products", d, "trials", trials)


def primitive_root_of_order(order, prime):
    for b in range(2, prime):
        z = pow(b, (prime-1)//order, prime)
        if all(pow(z, d, prime) != 1 for d in range(1, order)):
            assert pow(z, order, prime) == 1
            return z
    raise AssertionError("wrong field")


def invertible(matrix, prime):
    for i in range(len(matrix)):
        j = next(j for j in range(i, len(matrix)) if matrix[j][i] % prime)
        matrix[i], matrix[j] = matrix[j], matrix[i]
        inv = pow(matrix[i][i], -1, prime)
        row = [(x*inv) % prime for x in matrix[i][i:]]
        for j in range(i+1, len(matrix)):
            s = matrix[j][i] % prime
            if s:
                matrix[j][i:] = [(x-s*y) % prime
                                  for x, y in zip(matrix[j][i:], row)]


def test_roots(m):
    """Check projected marker readings and limiting rank over a prime.

    The specialization sends the primitive 4m-th root to one of exact
    order 4m mod p. A full-rank minor here certifies nonvanishing of
    the corresponding cyclotomic minor in characteristic zero.
    """
    n, d = m*m, m**3
    prime = next(p for p in range(420*2500+1, 2_000_000, 420)
                 if all(p % j for j in range(2, isqrt(p)+1)))
    root = primitive_root_of_order(4*m, prime)
    unit, omega = pow(root, m, prime), pow(root, 4, prime)
    assert unit**2 % prime == prime-1
    half, half_i = pow(2, -1, prime), pow(2*unit, -1, prime)

    def marker(lam):
        # cos of the root angle + lam * sin of that angle.
        out = []
        for i in range(m):
            x, y = pow(omega, i, prime), pow(omega, -i, prime)
            out.append(((x+y)*half + lam*(x-y)*half_i) % prime)
        return out

    a, b, c = map(marker, (113, 157, 181))
    squares = {(x*y)**2 % prime for x in a for y in b}
    assert len(squares) == n and 0 not in squares and len(set(c)) == m
    # Values of G may be specialized in the rank test. Disjoint
    # ordered real intervals enter the proof, never this field check.
    r = 517
    values = {c[j]: pow(r, j-1, prime) for j in range(1, m)}
    g = [lagrange(x, values) for x in c]
    g = [(y.numerator * pow(y.denominator, -1, prime)) % prime for y in g]
    assert all(g)
    rows = []
    for x, y, i in product(a, b, range(m)):
        p = x*y % prime
        h = (p*p*g[i]) % prime
        row = [p*pow(c[i], j, prime) % prime for j in range(m-1)]
        row.append(p*c[i]*g[i] % prime)
        for seed, steps in ((p*(c[i]-c[0]), (m-1)*(n-1)),
                            (p*prod(c[i]-z for z in c[2:]), n-1)):
            for _ in range(steps):
                seed = seed*h % prime
                row.append(seed)
        assert len(row) == d
        rows.append(row)
    invertible(rows, prime)
    print("PASS root marker limiting rank", d, "mod", prime)


if __name__ == "__main__":
    for size in (3, 5):
        test_circuit(size)
    for size in (3, 5, 7):
        test_roots(size)
