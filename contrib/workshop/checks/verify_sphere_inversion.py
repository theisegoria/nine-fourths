"""Exact checks for docs/SPHERE_INVERSION.md. Requires Python 3 and SymPy."""
from sympy import I, Matrix, Rational, diag, eye, zeros
from sympy.polys.matrices import DomainMatrix


def comm(x, y):
    return x*y - y*x


def check(n, planar=False, t=1):
    # Increasing magnetic order, conjugated so the raising entries are one.
    r = n - 1
    weights = [(j+1)*(r-j) for j in range(r)]
    z = diag(*(j - Rational(r, 2) for j in range(n)))
    up, down = zeros(n), zeros(n)
    for j, d in enumerate(weights):
        up[j+1, j], down[j, j+1] = 1, d
    assert comm(up, down) == 2*z

    def lap(x):
        return (comm(z, comm(z, x)) +
                (comm(up, comm(down, x)) + comm(down, comm(up, x)))/2)

    def field(x):
        return comm(x, lap(x)).expand()

    def triples(x):
        return Matrix([[x[j+1, j+1] - x[j, j], x[j+1, j], x[j, j+1]/d]
                       for j, d in enumerate(weights)])

    def edges(y):
        # Invert the two successive differences on the three low bands.
        accum = zeros(1, 3)
        diagonal = 0
        out = []
        for j, d in enumerate(weights):
            diagonal += y[j, j]
            accum -= Matrix([[d*y[j+1, j], -y[j, j+1], -diagonal]])
            if j+1 < r:
                out.extend(accum / (d*weights[j+1]))
        assert diagonal + y[r, r] == 0 and accum == zeros(1, 3)
        return out

    def wedges(v):
        return [v[j, a]*v[j+1, b] - v[j, b]*v[j+1, a] for j in range(r-1)
                for a, b in ((0, 1), (0, 2), (1, 2))]

    x = z.copy()
    for j, d in enumerate(weights):
        phase = 0 if planar else I*j*j
        x[j+1, j] = t*(j + phase)
        x[j, j+1] = t*d*(j - phase)
    metric = eye(n)
    for j, d in enumerate(weights):
        metric[j+1, j+1] = metric[j, j]*d
    assert x.H*metric == metric*x and x.trace() == 0
    assert lap(z) == 2*z
    v = triples(x)
    for j in range(r-2):
        assert v[j:j+3, :].det() == (0 if planar else -4*I*t*t)
    assert edges(field(x)) == [e.expand() for e in wedges(v)]

    # Use actual field evaluations, including every low and high direction.
    low, high = [], []
    for j in range(r):
        h = zeros(n)
        h[j, j], h[r, r] = 1, -1
        low.append(h)
    for j in range(n):
        for k in range(n):
            if j != k:
                h = zeros(n)
                h[j, k] = 1
                (low if abs(j-k) == 1 else high).append(h)
    low_cols, high_cols, full = [], [], []
    for idx, h in enumerate(low + high):
        y = (field(x+h)-field(x-h))/2
        assert all((g*y).trace().expand() == 0 for g in (z, up, down))
        full.append(y.reshape(n*n, 1))
        if idx < len(low):
            plus, minus = wedges(triples(x+h)), wedges(triples(x-h))
            assert edges(y) == [((p-m)/2).expand() for p, m in zip(plus, minus)]
            low_cols.append(Matrix(edges(y)))
        else:
            y0 = (field(z+h)-field(z-h))/2
            assert y0 == comm(z, lap(h)-2*h)
            assert all(y0[j, k] == 0 and (j != k or y[j, k] == 0)
                       for j in range(n) for k in range(n) if abs(j-k) <= 1)
            high_cols.append(y0.reshape(n*n, 1))

    low_rank = Matrix.hstack(*low_cols).rank() if r > 1 else 0
    high_rank = Matrix.hstack(*high_cols).rank() if high_cols else 0
    # DomainMatrix avoids symbolic expression swell in exact elimination.
    rank = DomainMatrix.from_Matrix(Matrix.hstack(*full)).to_field().rank()
    loss = n-3 if planar else 0
    assert low_rank == 3*(n-2)-loss and high_rank == (n-1)*(n-2)
    # The limiting rank need not hold at every nonzero t.
    exceptional = planar and n == 3 and t == 1
    assert rank == n*n-4-loss-int(exceptional)
    print(n, "planar" if planar else "moment", t, low_rank, high_rank, rank)


def cartesian():
    # A Householder rotation and the Cartesian generators in the original frame.
    v = Matrix([1, 2, -3])
    o = eye(3) - 2*v*v.T/v.dot(v)
    assert o.T*o == eye(3)
    generators = []
    for j in range(3):
        e = zeros(3)
        e[j, (j+1) % 3], e[(j+1) % 3, j] = 1, -1
        generators.append(e)
    for c in [zeros(3), Matrix([[0, 2, -5], [2, 0, 1], [-5, 1, 0]])]:
        for b in [diag(-1, 0, 1), diag(3, -5, 2)]:
            a = Matrix(3, 3, lambda j, k: 0 if j == k else
                       3*c[j, k]/(b[k, k]-b[j, j]))
            w = o*(a+I*b)*o.T
            p = o*(a/2+I*b/6)*o.T
            assert w.H == -w and w.trace() == 0
            assert -sum((comm(e, comm(e, p)) for e in generators), zeros(3)) == w
            assert comm(p, w).expand() == I*o*c*o.T


def spin_four():
    from sympy import sqrt, symbols, factor, solve
    z = diag(-3, -1, 1, 3)/2
    up = zeros(4)
    for j in range(3):
        up[j+1, j] = sqrt((j+1)*(3-j))
    x, y = (up+up.T)/2, (up-up.T)/(2*I)
    spins = [x, y, z]

    def lap(p):
        return sum((comm(a, comm(a, p)) for a in spins), zeros(4)).expand()

    def br(p, q):
        return (I*comm(p, q)).expand()

    def flat(p):
        return p.reshape(16, 1)

    quad = 4*z**2-5*eye(4)
    cub = 20*z**3-41*z
    assert lap(quad) == 6*quad and lap(cub) == 12*cub
    even = [quad, br(x, quad), br(y, quad), x*x-y*y, x*y+y*x]
    assert Matrix.hstack(*map(flat, even)).rank() == 5
    assert all(lap(p) == 6*p for p in even)
    slope = symbols("slope", real=True)
    d = 4*z-6*slope*cub
    assert factor((quad*d**2).trace()+256*(9*slope+1)*(36*slope-1)) == 0
    assert br(x, cub)[0, 1] != 0 and br(y, cub)[0, 1] != 0
    for root, expected in [(Rational(1, 36), [-5, -5, 5, 5]),
                           (-Rational(1, 9), [-10, 10, -10, 10])]:
        assert d.subs(slope, root) == diag(*expected)

    # Prescribe a mixed target with a regular cubic zero at the z axis.
    # Construct B by solving in the even subspace and check the original Q.
    for c0 in [br(x, cub)/48, br(y, cub)/48]:
        assert lap(c0) == 12*c0 and c0[0, 1] != 0
        u, v = quad, 10*br(z, c0)
        poly = (u*(d-6*c0)**2).trace().expand()
        # Doubling C0 at fixed spin amplitude loses both real roots.
        assert solve((u*(d-12*c0)**2).trace().expand(), slope) == []
        roots = solve(poly, slope)
        assert len(roots) == 2 and all(r.is_real for r in roots)
        for r in roots:
            c = c0 + r*cub
            operator = 4*z-6*c
            kernel = (operator**2).expand()
            kernel -= kernel.trace()*eye(4)/4
            assert kernel != zeros(4) and lap(kernel) == 6*kernel
            assert (kernel*u).trace().expand() == 0
            mat = Matrix.hstack(*(flat(br(operator, p)) for p in even))
            assert mat.rank() == 4
            sol, params = mat.gauss_jordan_solve(flat(u))
            sol = sol.subs(dict.fromkeys(params, 0))
            b = sum((s*p for s, p in zip(sol, even)), zeros(4)).expand()
            stream = I*(z+b+c)
            w = lap(stream)
            assert w.H == -w and w.trace() == 0
            assert comm(stream, w).expand() == I*(u+v)
    print("Size four: both kernel branches and four exact mixed inverses passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable certificate checks")
    print("N family t low high-at-zero full")
    for size in range(2, 9):
        check(size)
        if size >= 3:
            check(size, planar=True)
    check(3, planar=True, t=Rational(1, 2))
    spin_four()
    cartesian()
    print("Cartesian inverse checks passed")
