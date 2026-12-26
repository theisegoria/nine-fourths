"""Exact checks for docs/TORUS_SUM.md. Requires Python 3 and SymPy."""
from itertools import product
from sympy import I, Matrix, diag, eye, sqrt


def remaining(n):
    return [(a, b) for a, b in product(range(n), repeat=2)
            if min(a, n-a)**2 + min(b, n-b)**2 > 1]


def small(n, q, cols, expected):
    u = diag(*((q**j).expand() for j in range(n)))
    v = eye(n)[:, list(range(1, n)) + [0]]
    assert (u*v-q*v*u).expand().is_zero_matrix
    columns = []
    for a, b in [(1, 2), (3+I, 4+3*I)]:
        x = a*u+b*v
        stream = I*(x+x.H)
        assert (stream.H+stream).is_zero_matrix and stream.trace().expand() == 0
        for j, k in remaining(n):
            h = u**j*v**k
            out = ((stream*h-h*stream)/I).expand()
            columns.append(out.reshape(n*n, 1))
    minor = Matrix.hstack(*columns)[:-1, cols]
    assert minor.det(method="domain-ge").expand() == expected.expand()
    print(n, "exact minor", expected)


def coverage(n):
    # Commutator coefficient as a difference of two powers of q.
    def bracket(p, h):
        a, b = p
        j, k = h
        return ((a+j) % n, (b+k) % n), ((-b*j) % n, (-a*k) % n)

    modes = remaining(n)
    seen = set()
    for p in [(1, 0), (0, 1)]:
        for h in modes:
            out, (x, y) = bracket(p, h)
            if x != y:
                seen.add(out)
    assert set(product(range(n), repeat=2))-seen == {(0, 0), (1, 1)}
    assert (2, 1) in modes and (3, 0) in modes
    assert bracket((1, 0), (2, 1)) == ((3, 1), (0, n-1))
    assert bracket((-1, 0), (2, 1)) == ((1, 1), (0, 1))
    assert bracket((0, 1), (3, 0)) == ((3, 1), (n-3, 0))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable certificate checks")
    small(3, (-1+I*sqrt(3))/2, list(range(8)), -3831624*sqrt(3)*I)
    small(4, I, [0, 1, 2, 3, 4, 5, 7, 8, 9, 11, 12, 13, 14, 16, 18],
          -824633720832*(1+I))
    for size in range(5, 33):
        coverage(size)
    print("Joint coverage and missing-mode cancellation passed for N = 5 through 32")
