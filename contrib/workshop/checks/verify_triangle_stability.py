"""Exact regressions for docs/TRIANGLE_STABILITY.md. Python 3.10+."""
from itertools import product
from fractions import Fraction as Q


def check_identities(n):
    # Free abelian exponents for all 3 n² edge symbols.
    def edge(t, i, j):
        return 1 << (8 * (t*n*n + i*n + j))

    def d(i, j, k):
        return edge(0, i, j) + edge(1, j, k) + edge(2, k, i)

    # Each signed coefficient has absolute value below 256, so the least
    # nonzero base-256 digit cannot be cancelled by any higher terms.
    for o in range(n):
        def u(i):
            return -edge(2, o, i)

        def v(j):
            return edge(1, j, o)

        def w(k):
            return edge(2, k, o) + u(o)

        for i, s, j, t, k, r in product(range(n), repeat=6):
            residual = (d(i, s, o) + d(o, j, t) - d(o, j, o)
                        + d(r, o, k) + d(o, o, o) - d(r, o, o) - d(o, o, k))
            gram = u(i) + v(j) + w(k) - u(r) - v(s) - w(t)
            direct = edge(0, i, s) + edge(1, j, t) + edge(2, k, r)
            assert direct == gram + residual
            if (i, j, k) == (r, s, t):
                assert residual == d(i, j, k)
    return n**7


def mul(a, b):
    x, y = a
    r, s = b
    return x*r-y*s, x*s+y*r


def power(q, k):
    if k < 0:
        return power((q[0], -q[1]), -k)
    result = (1, 0)
    for _ in range(k):
        result = mul(result, q)
    return result


def check_extremizer(m):
    # Rational unit point with angle 2 atan(1/m), below pi/14 for m >= 10.
    re, im = Q(m*m-1, m*m+1), Q(2*m, m*m+1)
    assert re**2 + im**2 == 1
    gram = [[[0, 0] for _ in range(27)] for _ in range(27)]
    leakage = 0
    for signs in product((-1, 1), repeat=8):
        sigma = signs[0]
        q = (re, sigma*im)
        for x, y, z in product(range(2), repeat=3):
            a = power(q, 1-2*x-2*y+4*x*y)
            b = power(q, 4*y*z)
            c = power(q, -2*z+4*z*x)
            assert mul(mul(a, b), c) == power(q, (1, -1, 1, 7)[x+y+z])

        # Represent the vertex phases by exponents modulo 4.
        u = [1-signs[1], -sigma, 0]
        v = [1-s for s in signs[2:5]]
        w = [1-s for s in signs[5:]]
        joint = [i+j+k for i, j, k in product(u, v, w)]
        for i, p in enumerate(joint):
            for j, r in enumerate(joint):
                h = (p-r) % 4
                gram[i][j][h % 2] += 1 if h < 2 else -1
        leakage += mul((0, -sigma), power(q, 7))[0]
    for i, j in product(range(27), repeat=2):
        assert gram[i][j] == [256 * (i == j), 0]
    c7, s7 = power((re, im), 7)
    assert leakage == 256*s7
    assert c7 == 64*re**7 - 112*re**5 + 56*re**3 - 7*re
    assert (1-c7) <= 49*(1-re)
    return (1-c7)/(1-re)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print("Entry identities", sum(check_identities(n) for n in range(1, 6)))
    ratios = [check_extremizer(m) for m in (10, 20, 100, 1000, 10000)]
    assert ratios == sorted(ratios)
    assert Q(489999, 10000) < ratios[-1] < 49
    print("Five exact phase laws, 256 atoms each, 27 orthogonal products")
