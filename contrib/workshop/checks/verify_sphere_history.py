"""Exact coefficient tests for indistinguishable spherical histories."""
from itertools import product

from sympy import I, Matrix, Rational, diag, eye, symbols, zeros

from verify_sphere_observation import bracket, ladder


def check(n):
    e, f, z = ladder(n)
    r = n-1
    lam = r*n
    omega = sum(Rational(1, j*(n-j)) for j in range(1, n))-Rational(2, lam)
    assert omega > 0

    def lap(x):
        return (bracket(z, bracket(z, x)) +
                (bracket(e, bracket(f, x))+bracket(f, bracket(e, x)))/2)

    # Coefficients of exp(i omega t) and exp(-i omega t).
    u, v = I*e**r, I*f**r
    metric = eye(n)
    for j in range(1, n):
        metric[j, j] = metric[j-1, j-1]*j*(n-j)
    assert u.H*metric == -metric*v
    assert lap(u) == lam*u and lap(v) == lam*v
    assert lap(z) == 2*z

    def potential(values):
        prefix = 0
        entries = [0]
        for j in range(r):
            prefix += values[j]
            entries.append(entries[-1]-Rational(prefix, (j+1)*(r-j)))
        p = diag(*entries)
        p -= eye(n)*p.trace()/n
        assert lap(p) == diag(*values)
        return p

    def frequency(values):
        p = potential(values)
        return p[r, r]-p[0, 0]-Rational(values[-1]-values[0], lam)

    # Independent rank check on all traceless diagonals, with and without spin.
    basis = [[int(k == j)-int(k == r) for k in range(n)] for j in range(r)]
    rows = Matrix([[frequency(b) for b in basis],
                   [(z*diag(*b)).trace() for b in basis]])
    assert rows.rank() == (1 if n <= 4 else 2)

    if n >= 5:
        # Solve for an odd diagonal stream P with the required frequency gaps.
        width = 4 if n >= 9 else 2
        block = eye(width)
        for j in range(width):
            h = zeros(n)
            h[j, j] = 1
            block[:, j] -= lap(h).diagonal().T[:width, :]/lam
        target = Matrix([(-1)**(j+1) for j in range(width)])
        p = zeros(n)
        for j, entry in enumerate(block.inv()*target):
            p[j, j], p[r-j, r-j] = I*entry, -I*entry
        w = lap(p)
        assert list((p-w/lam).diagonal())[:width] == list(I*target)
        hidden = I*bracket(f, e**r)
        dual = -metric.inv()*hidden.H*metric
        assert hidden != zeros(n) and lap(hidden) == lam*hidden and lap(dual) == lam*dual
        phase, time = symbols("phase time", nonzero=True)
        moving = time*u+v/time
        static = phase*hidden+dual/phase
        change = eye(n)
        change[1, 1], change[r-1, r-1] = 1/phase, phase
        other = symbols("other", nonzero=True)
        if width == 4:
            h = bracket(f, bracket(f, hidden))
            assert h != zeros(n) and lap(h) == lam*h
            static += other*h-metric.inv()*h.H*metric/other
            change[2, 2], change[r-2, r-2] = phase/other, other/phase
            change[3, 3], change[r-3, r-3] = 1/other, other
        x = w+static+moving
        stream = p+(static+moving)/lam
        assert (bracket(stream, x)-2*I*(time*u-v/time)).expand() == zeros(n)
        for mat in (x, stream):
            assert (mat*change-change*mat.subs({phase: 1, other: 1})).expand() == zeros(n)
        for g in (e, f, z):
            assert (static*g).trace().expand() == 0
        assert not (stream*x).trace().expand().has(phase, other)

    # Enumerate independent swaps on the reflected diagonal.
    count = (n-2)//4
    invariants = set()
    seen = set()
    for choice in product((-1, 1), repeat=count):
        values = [0]*n
        for j, a in enumerate(choice):
            a *= j+1
            values[2*j+1] = values[r-2*j-1] = a
            values[2*j+2] = values[r-2*j-2] = -a
        values[0], values[r] = -1, 1
        w = I*diag(*values)
        p = I*potential(values)
        assert w.trace() == 0 and lap(p) == w
        assert bracket(p, w) == zeros(n)
        for h, sign in ((u, 1), (v, -1)):
            assert bracket(p, h)+bracket(h/lam, w) == sign*I*omega*h
        # Both corner modes share the same multiplier, so all their
        # mutual contributions cancel. Check invariants at phase one.
        x, stream = w+u+v, p+(u+v)/lam
        assert x.H*metric == -metric*x
        assert bracket(stream, x) == I*omega*(u-v)
        spin = tuple((x*g).trace() for g in (e, f, z))
        invariants.add((spin, (stream*x).trace(), tuple(x.charpoly().all_coeffs())))
        seen.add(tuple(values))
    assert len(invariants) == 1 and len(seen) == 2**count
    print(n, "torus" if n >= 9 else "circle" if n >= 5 else "diagonal only", "fixed-spin diagonal nullity", r-rows.rank(), "diagonal examples", len(seen))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for size in range(3, 19):
        check(size)
