"""Exact and numerical checks for docs/TORUS_SUM.md. Requires Python 3 and SymPy."""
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


def real_pair(n):
    """Exact routing checks and numerical line inverses using the clock spectrum."""
    from cmath import exp, pi
    from math import sin

    q = exp(2j*pi/n)
    c = exp(1j*pi/(2*n))
    inner = {0, 1, n-1}
    modes = set(remaining(n))
    routes = [(0, 2*e, d, e, d) for e, d in product((-1, 1), repeat=2)]
    routes += [(0, 1, d, 0, d) for d in (-1, 1)]
    routes += [(1, e, 1, e, 0) for e in (-1, 1)]
    assert len({(p, a % n, b % n) for p, a, b, _, _ in routes}) == 8
    assert {(x % n, y % n) for _, _, _, x, y in routes} == set(product(inner, repeat=2))-{(0, 0)}
    spills = {}
    for slot, a, b, x, y in routes:
        assert (a % n, b % n) in modes
        assert (abs(a-x), abs(b-y)) == (1-slot, slot)
        assert abs(a if slot else b) == 1
        spill = ((2*a-x) % n, (2*b-y) % n)
        assert not all(j in inner for j in spill)
        spills[spill] = spills.get(spill, 0)+1
    assert max(spills.values()) <= 3

    # A clock commutator is diagonal on matrix units. Check the gap
    # independently, then invert an impulse by the cyclic Fourier formula.
    clock = [(c*q**j+(c*q**j).conjugate()).real for j in range(n)]
    for b in range(2, n-1):
        assert all((a, b) in modes and (b, a) in modes for a in range(n))
        gap = [1j*(clock[j]-clock[(j-b) % n]) for j in range(n)]
        assert min(map(abs, gap)) >= 4*sin(pi/n)*sin(pi/(2*n))-1e-12
        h = [sum(q**(-j*a)/gap[j] for j in range(n))/n for a in range(n)]
        for a in range(n):
            out = 1j*(c*(1-q**(-b))*h[a-1] +
                      c.conjugate()*(1-q**b)*h[(a+1) % n])
            assert abs(out-int(a == 0)) < 1e-10


def iteration(n):
    """Optional independent dense least-norm test for both symbols."""
    import numpy as np

    q = np.exp(2j*np.pi/n)
    c = np.exp(1j*np.pi/(2*n))
    u = np.diag(q**np.arange(n))
    v = np.roll(np.eye(n), 1, axis=0)
    pair = np.array([1j*(c*x+(c*x).conj().T) for x in (u, v)])
    power = np.linalg.matrix_power
    modes = np.array([[power(u, a)@power(v, b) for b in range(n)]
                      for a in range(n)])/np.sqrt(n)
    basis = np.array([modes[j, k] for j, k in remaining(n)])
    norm = np.linalg.norm
    rng = np.random.default_rng(n)
    target = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n))
    target -= target.conj().T
    target -= np.eye(n)*np.trace(target)/n
    indices = np.arange(n)
    for s in (np.minimum(indices, n-indices)**2, 4*np.sin(indices*np.pi/n)**2):
        weights = s[:, None]+s[None, :]

        def lap(x):
            coeff = np.einsum("abij,...ij->...ab", modes.conj(), x)
            return np.einsum("abij,...ab->...ij", modes, coeff*weights)

        def field(x):
            y = lap(x)
            return (x@y-y@x).sum(axis=0)

        # Independently solve the derivative by SVD on the full complement.
        columns = lap(basis)-s[1]*basis
        jac = np.vstack([x@columns-columns@x for x in pair]).reshape(-1, n*n).T
        assert np.linalg.matrix_rank(jac, tol=1e-9) == n*n-1
        inv = np.linalg.pinv(jac, rcond=1e-11)
        a = (1+1/np.sin(np.pi/(2*n)))/(2*np.sin(np.pi/n)*s[1])
        assert norm(inv, 2) <= a
        rho = 1/(8*a*weights.max())
        scale = (2*a*norm(target)/rho)**0.5
        h = np.zeros_like(pair)
        previous = np.inf
        for _ in range(5):
            coeff = inv@(target/scale**2-field(h)).ravel()
            nxt = np.einsum("pa,aij->pij", coeff.reshape(2, -1), basis)
            nxt = (nxt-nxt.conj().transpose(0, 2, 1))/2
            step = norm(nxt-h)
            assert norm(nxt) <= rho and step <= previous/2+1e-14
            h, previous = nxt, step
        error = norm(field(scale*(pair+h))-target)/norm(target)
        assert error < 1e-8
        print(n, "first weight", s[1], "relative residual", error)


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser()
    parser.add_argument("--iterate", action="store_true", help="also test with NumPy")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O to enable certificate checks")
    small(3, (-1+I*sqrt(3))/2, list(range(8)), -3831624*sqrt(3)*I)
    small(4, I, [0, 1, 2, 3, 4, 5, 7, 8, 9, 11, 12, 13, 14, 16, 18],
          -824633720832*(1+I))
    for size in range(5, 33):
        coverage(size)
        real_pair(size)
    print("Coverage, cancellation, real routing and numerical line inverses passed for N = 5 through 32")
    if args.iterate:
        for size in range(5, 9):
            iteration(size)
