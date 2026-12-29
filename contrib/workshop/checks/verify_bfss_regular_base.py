# SPDX-License-Identifier: Apache-2.0
"""Exact finite controls for BFSS_REGULAR_BASE.md. Python standard library."""
from fractions import Fraction
from itertools import product


if not __debug__:
    raise SystemExit("Assertions are required. Rerun without -O.")


def matrix(n, entry):
    return [[entry(i, j) for j in range(n)] for i in range(n)]


def ident(n):
    return matrix(n, lambda i, j: int(i == j))


def dense(n, k):
    return matrix(n, lambda i, j: ((k+3*i+1)*(j+2)+k*i+j*j) % 11 - 5)


def transpose(a):
    return list(map(list, zip(*a)))


def add(*args):
    return matrix(len(args[0]), lambda i, j: sum(a[i][j] for a in args))


def scale(c, a):
    return [[c*x for x in row] for row in a]


def mul(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col, strict=True)) for col in cols] for row in a]


def bracket(a, b):
    return add(mul(a, b), scale(-1, mul(b, a)))


def force(a, b):
    return bracket(a, bracket(a, b))


def block(a, m, r=0, c=0):
    return [row[c:c+m] for row in a[r:r+m]]


def put(a, b, r=0, c=0):
    for i, row in enumerate(b):
        a[r+i][c:c+len(row)] = row


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def center_last(a):
    a[-1][-1] -= trace(a)
    return a


def subtract_affine(h, z, u, v):
    result = force(add(h, u), add(z, v))
    affine = add(force(h, z), force(h, v), bracket(h, bracket(u, z)), bracket(u, bracket(h, z)))
    return add(result, scale(-1, affine))


def controls(m):
    basis = [matrix(m, lambda i, j: int((i, j) == (r, c)))
             for r, c in product(range(m), repeat=2)]
    yield from product(basis, basis)
    yield dense(m, 3), dense(m, 6)
    yield dense(m, 2), dense(m, 7)


def full_checks():
    cases = 0
    for n in range(2, 9):
        m = n//2
        # A cyclic permutation has zero trace for m > 1.
        d = matrix(m, lambda i, j: int((i+1) % m == j))
        inv = transpose(d)
        fixed = scale(0, ident(n))
        put(fixed, d, m, m)
        if n == 3:
            fixed[-1][-1] = -1
        if n == 2:
            # Also check the distinct trace-free characteristic-zero case below.
            h, z = [[-1, 7], [-4, 1]], center_last(dense(n, 8))
            u, v = [[0, Fraction(3, 2)], [0, 0]], [[0, 0], [5, 0]]
            assert subtract_affine(h, z, u, v)[0][0] == 15
            assert force([[-1, 0], [0, 1]], v)[0][0] == 0
            assert force([[-1, Fraction(3, 2)], [0, 1]], v)[0][0] == 15
        else:
            assert trace(fixed) == 0
        # S = [W,H W,E] is nontrivial. Construct H = S T S^-1 over the integers.
        s = ident(n)
        put(s, dense(m, 2), 0, m)
        if n % 2:
            s[-1][m] = 3
        sinv = add(scale(2, ident(n)), scale(-1, s))
        assert mul(s, sinv) == ident(n)
        t = dense(n, 7)
        for i, j in product(range(n), range(m)):
            t[i][j] = int(i == j+m)
        put(t, d, m, m)
        if n % 2:
            center_last(t)
        h = mul(mul(s, t), sinv)
        z = center_last(dense(n, 9))
        assert all(h[i][j] == s[i][j+m] for i, j in product(range(n), range(m)))
        assert mul(block(mul(sinv, mul(h, h)), m, m, 0), inv) == ident(m)
        if n > 2:
            assert trace(h) == trace(z) == 0
        for a, b in controls(m):
            u, v = scale(0, ident(n)), scale(0, ident(n))
            put(u, mul(a, inv), 0, m)
            put(v, b, m, 0)
            expected = mul(a, b)
            assert block(force(add(fixed, u), v), m) == expected
            x, y = mul(mul(s, u), sinv), mul(mul(s, v), sinv)
            residual = subtract_affine(h, z, x, y)
            assert block(mul(mul(sinv, residual), s), m) == expected
            cases += 1
    return cases


def char_two():
    for a, b, c in product(range(2), repeat=3):
        for i, j, k, l in product(range(2), repeat=4):
            out = force([[a, b], [c, a]], [[i, j], [k, l]])
            assert all(x % 2 == 0 for row in out for x in row)
    # All 256 pairs of two by two binary matrices at trace-free N = 4.
    d = [[0, 1], [1, 0]]
    for bits in product(range(2), repeat=8):
        a = matrix(2, lambda i, j: bits[2*i+j])
        b = matrix(2, lambda i, j: bits[4+2*i+j])
        x, y = scale(0, ident(4)), scale(0, ident(4))
        put(x, d, 2, 2)
        put(x, mul(a, d), 0, 2)
        put(y, b, 2, 0)
        assert trace(x) == trace(y) == 0
        assert block(force(x, y), 2) == mul(a, b)  # Already over the integers.


def realify(r, i):
    # Exact representation of R+iI as a real matrix over the rationals.
    n = len(r)
    a = scale(0, ident(2*n))
    put(a, r)
    put(a, scale(-1, i), 0, n)
    put(a, i, n, 0)
    put(a, r, n, n)
    assert a == transpose(a) and trace(a) == 0
    return a


def hermitian_checks():
    cases = failures_without_correction = 0
    for n in range(2, 6):
        m = n//2
        zero = scale(0, ident(n))
        # Pair eigenvalues -16j and 9j with exact (3/5,4/5) rotations.
        diag = [-16*j for j in range(1, m+1)] + [9*j for j in range(1, m+1)] + [0]*(n % 2)
        t = Fraction(-sum(diag), n)
        g = ident(n)
        for j in range(m):
            g[j][j] = g[m+j][m+j] = Fraction(3, 5)
            g[m+j][j], g[j][m+j] = Fraction(4, 5), Fraction(-4, 5)
        assert mul(transpose(g), g) == ident(n)
        spectrum = matrix(n, lambda i, j: (diag[i]+t)*int(i == j))
        h = mul(mul(transpose(g), spectrum), g)
        assert block(h, m) == scale(t, ident(m))
        d = add(block(h, m, m, m), scale(-t, ident(m)))
        inv = matrix(m, lambda i, j: Fraction(-int(i == j), 7*(i+1)))
        assert mul(d, inv) == ident(m)
        r, i = dense(n, 3), dense(n, 7)
        r = center_last(add(r, transpose(r)))
        i = add(i, scale(-1, transpose(i)))
        hh, zz = realify(h, zero), realify(r, i)

        def encode(p, qr, qi):
            ur, vr, vi = [scale(0, ident(n)) for _ in range(3)]
            put(ur, p, 0, m)
            put(vr, qr, m, 0)
            put(vi, qi, m, 0)
            return (realify(add(ur, transpose(ur)), zero),
                    realify(add(vr, transpose(vr)), add(vi, scale(-1, transpose(vi)))))

        def decode(out):
            return scale(Fraction(1, 2), add(block(out, m), block(out, m, n, 0)))

        fixed = scale(Fraction(-m, n), ident(n))
        for j in range(m):
            fixed[m+j][m+j] += 1
        base = realify(fixed, zero)
        for a, b in controls(m):
            ab = mul(a, b)
            u, v = encode(a, b, b)
            assert decode(force(add(base, u), v)) == ab
            p = mul(a, inv)

            def corrected(w):
                z2 = mul(block(w, m, m, m), transpose(p))
                z1 = mul(transpose(p), block(w, m))
                return add(b, mul(inv, add(z2, scale(-1, z1))))

            u, v = encode(p, corrected(r), corrected(i))
            out = subtract_affine(hh, zz, u, v)
            assert block(out, m) == add(ab, transpose(ab))
            assert block(out, m, n, 0) == add(ab, scale(-1, transpose(ab)))
            assert decode(out) == ab
            _, uncorr = encode(p, b, b)
            failures_without_correction += decode(subtract_affine(hh, zz, u, uncorr)) != ab
            cases += 1
    assert failures_without_correction > 0
    return cases, failures_without_correction


if __name__ == "__main__":
    print(f"{full_checks()} fixed and changed-basis matrix controls passed for N = 2..8")
    char_two()
    print("128 trace-free N = 2 zero cases and 256 trace-free N = 4 products passed over F2")
    count, failures = hermitian_checks()
    print(f"{count} exact Hermitian controls passed for N = 2..5, {failures} fail without correction")
