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


def two_spins(n):
    """Exact real ladder checks using the unnormalized Hilbert-Schmidt norm."""
    from sympy import sqrt
    z = diag(*(j-Rational(n-1, 2) for j in range(n)))
    up = zeros(n)
    for j in range(n-1):
        up[j+1, j] = sqrt((j+1)*(n-1-j))
    x, y = (up+up.T)/2, (up-up.T)/(2*I)

    def br(a, b):
        return (I*comm(a, b)).expand()

    def lap(a):
        return sum((comm(j, comm(j, a)) for j in (x, y, z)), zeros(n)).expand()

    def norm2(a):
        return (a.H*a).trace().expand()

    def linear(pair, potentials):
        return sum((br(j, h/2-p) for j, h, p in zip((x, y), pair, potentials)),
                   zeros(n)).expand()

    def field(pair, potentials):
        return sum((br(j/2+p, j+h) for j, h, p in zip((x, y), pair, potentials)),
                   zeros(n)).expand()

    # Highest magnetic weights attain the worst bound at degree two.
    for ell in range(2, n):
        lam = ell*(ell+1)
        beta = Rational(1, 2)-Rational(1, lam)
        target = up**ell+(up.T)**ell
        assert lap(target) == lam*target
        h = -br(z, target)/(ell**2*beta)
        assert lap(h) == lam*h
        assert br(z/2+h/lam, z+h) == target
        pair = [-br(j, target)/(ell*beta) for j in (x, y)]
        pots = [p/lam for p in pair]
        assert linear(pair, pots) == field(pair, pots) == target
        assert sum(map(norm2, pair)) == norm2(target)/(ell*beta**2)
        if ell == 2:
            assert sum(map(norm2, pair)) == 9*norm2(target)/2

    if n != 5:
        return

    # Construct a right inverse independently by dense exact linear algebra.
    cols = lambda a: a.reshape(n*n, 1)
    units = [eye(n*n)[:, k].reshape(n, n) for k in range(n*n)]
    lapmat = Matrix.hstack(*(cols(lap(u)) for u in units))
    proj = eye(n*n)-cols(eye(n))*cols(eye(n)).H/n
    for j in (x, y, z):
        proj -= cols(j)*cols(j).H/norm2(j)
    assert proj.rank() == n*n-4
    low = eye(n*n)-proj
    inverse = (lapmat+low).inv()*proj
    operators = [Matrix.hstack(*(cols(br(j, u)) for u in units)) for j in (x, y)]
    mat = Matrix.hstack(*(a*(proj/2-inverse) for a in operators))
    gram = (mat*mat.H).applyfunc(lambda a: a.expand())
    right = mat.H*(gram+low).inv()*proj
    assert (mat*right-proj).expand() == zeros(n*n)
    assert gram.rank() == n*n-4

    target = (up**2+(up.T)**2+up**3+(up.T)**3)/10000

    def lift(t):
        vec = (right*cols(t)).expand()
        pair = [vec[k:k+n*n, :].reshape(n, n) for k in (0, n*n)]
        pots = [(inverse*cols(h)).reshape(n, n).expand() for h in pair]
        assert all(h == h.H and lap(p) == h for h, p in zip(pair, pots))
        assert linear(pair, pots) == t
        return pair, pots

    assert norm2(target) < Rational(1, 144)
    first = field(*lift(target))-target
    second = field(*lift(target-first))-target
    assert 0 < norm2(second) < norm2(first) < norm2(target)
    print("Size five: exact two-spin right inverse and mixed residual decrease passed")


    # Transpose-skew outputs from a single real symmetric correction.
    def potential(h):
        return (inverse*cols(h)).reshape(n, n).expand()

    lift_matrix = (eye(n*n)/2-inverse).inv()

    def symmetric_lift(t):
        # Invert i[Z, .] off the diagonal, then I/2 - L^{-1} on H.
        pre = Matrix(n, n, lambda j, k: 0 if j == k else t[j, k]/(I*(j-k)))
        h = (lift_matrix*cols(pre)).reshape(n, n).expand()
        assert h == h.T == h.conjugate() and h.diagonal() == zeros(1, n)
        assert proj*cols(h) == cols(h)
        assert br(z, h/2-potential(h)) == t
        assert norm2(h) <= 9*norm2(t)
        return h

    skew = [(I*(u-u.T)) for u in units]
    basis = (proj*Matrix.hstack(*map(cols, skew))).columnspace()
    assert len(basis) == n*(n-1)//2-1
    for col in basis:
        symmetric_lift(col.reshape(n, n))
    extreme = x*z+z*x
    assert lap(extreme) == 6*extreme
    assert norm2(symmetric_lift(br(z, extreme))) == 9*norm2(extreme)
    t = I*(up**2-(up.T)**2+up**3-(up.T)**3)/10000
    assert norm2(t) < Rational(1, 24**2)
    # Both zero and nonzero diagonal corrections at fixed spin.
    fixed = (3*z*z-6*eye(n))/10000
    for diagonal in (zeros(n), fixed):
        assert proj*cols(diagonal) == cols(diagonal)
        assert norm2(diagonal) < Rational(1, 8**2)
        h = diagonal
        prev = norm2(t)
        for _ in range(3):
            h = diagonal + symmetric_lift(t-br(potential(h), h))
            error = br(z/2+potential(h), z+h)-t
            assert 0 < norm2(error) < prev
            prev = norm2(error)
    print("Size five: skew slice, sharp norm and two fixed-spin runs passed")


def constrained_limit():
    """Symbolic offset-two sum and independent high-band determinant probes."""
    from sympy import symbols, summation, cancel, factor
    n, j = symbols("n j", integer=True)
    m = symbols("m")
    quartic = m**4-(3*n**2-13)*m**2/14
    weight = (n**2-1)/4-m*(m+1)
    lap = (weight*(quartic-quartic.subs(m, m+1)) +
           weight.subs(m, m-1)*(quartic-quartic.subs(m, m-1)))
    assert (lap-20*quartic).expand().has(m) is False
    ratio = cancel((quartic.subs(m, m+2)-quartic)/(4*(m+1)))
    term = (j+1)*(n-1-j)*(j+2)*(n-2-j)*ratio.subs(m, j-(n-1)/2)
    total = summation(term.expand(), (j, 0, n-3))
    assert factor(210*total+n*(n**2-16)*(n**2-4)*(n**2-1)) == 0

    for size in range(5, 16):
        d = [(j+1)*(size-1-j) for j in range(size-1)]
        rows = Matrix([d, [(-1)**j*w for j, w in enumerate(d)],
                       list(eye(size-1)[1, :]), list(eye(size-1)[size-3, :])])
        assert rows.rank() == (3 if size == 6 else 4)
        spin = Matrix([2*j-size+1 for j in range(size)])
        lapdiag = zeros(size)
        for j, w in enumerate(d):
            step = eye(size)[:, j+1]-eye(size)[:, j]
            lapdiag += w*step*step.T
        if size >= 7:
            for j in range((size-1)//2):
                if size-1-2*j < 2:
                    continue
                u = eye(size)[:, size-1-j]-eye(size)[:, j]
                assert Matrix.hstack(u, spin, lapdiag*u).rank() == 3
        # A different diagonal: unit differences with spin removed at the left.
        a = [1]*len(d)
        a[0] -= Rational(sum(d), d[0])
        assert sum(x*y for x, y in zip(a, d)) == 0
        b = [0]+[x*y for x, y in zip(a, d)]+[0]
        p = [b[j]-b[j+1] for j in range(size)]
        for k in range(2, size):
            block = zeros(size-k)
            for j in range(size-k):
                gap = sum(a[j:j+k])
                diag_l = (size**2-1-(2*j-size+1)*(2*j+2*k-size+1))//2
                block[j, j] = gap*diag_l - (p[j+k]-p[j])
                if j:
                    block[j, j-1] = -gap*d[j-1]
                if j+1 < size-k:
                    block[j, j+1] = -gap*d[j+k]
            assert block.det() != 0
    print("Symbolic quartic sum and high-band probes through size 15 passed")


def regular_candidates(n, d):
    """Tridiagonal centres for n >= 7 in rational ladder coordinates."""
    r = n-1
    m = n*n-4
    # Degree of the product of the low determinants and positive high blocks.
    degree = 3*(r-1)+(n-1)*(n-2)//2
    base = [2*j-n+2 for j in range(r)]  # the differences of S3 squared
    for s in range(2, (r-1)*degree+3):
        jets = Matrix([[s**j, j*s**(max(j-1, 0)),
                        j*(j-1)*s**(max(j-2, 0))] for j in range(r)])
        jets -= Matrix.ones(r, 1)*(Matrix([d])*jets)/sum(d)
        for u in range(1, degree+2):
            a = [base[j]+u*jets[j, 0] for j in range(r)]
            values = [0]
            for gap in a:
                values.append(values[-1]+gap)
            diagonal = diag(*values)-eye(n)*Rational(sum(values), n)
            band = zeros(n)
            for j in range(r):
                b = jets[j, 1]+I*jets[j, 2]
                band[j+1, j], band[j, j+1] = b, d[j]*b.conjugate()
            for t in range(1, m+2):
                yield diagonal+t*band


def inverse_certificate(n):
    """Return a zero-spin real stream, its metric, and a local inverse certificate.

    The fourth return value represents the inverse derivative
    in the real basis returned alongside it. Radii are squared physical
    Hilbert-Schmidt norms. The search uses polynomially many candidates.
    """
    if n < 5:
        raise ValueError("Requires size at least five")
    d = [(j+1)*(n-1-j) for j in range(n-1)]
    weight = [1]
    for w in d:
        weight.append(weight[-1]*w)
    metric = diag(*weight)
    z = diag(*(j-Rational(n-1, 2) for j in range(n)))
    up = zeros(n)
    for j in range(n-1):
        up[j+1, j] = 1
    metric_inv = metric.inv()
    down = metric_inv*up.T*metric

    def lap(h):
        return (Rational(n*n-1, 2)*h-2*z*h*z-up*h*down-down*h*up).expand()

    # Real Hermitian coordinates. Eliminate two diagonal coordinates
    # and the first ladder edge using the trace and spin equations.
    basis = []
    for j in range(2, n):
        h = zeros(n)
        h[0, 0], h[1, 1], h[j, j] = j-1, -j, 1
        basis.append(h)
    for j in range(2, n):
        for k in range(j):
            for phase in (1, I):
                h = zeros(n)
                h[j, k] = d[0]*phase
                if j == k+1:
                    h[1, 0] = -d[k]*phase
                basis.append(h+metric_inv*h.H*metric)
    m = n*n-4
    assert len(basis) == m
    assert all(h.H*metric == metric*h and all((h*p).trace() == 0
               for p in (eye(n), z, up, down)) for h in basis)

    def coords(h):
        data = [h[j, j] for j in range(2, n)]
        for j in range(2, n):
            for k in range(j):
                data.extend((h[j, k]/d[0]).expand().as_real_imag())
        return Matrix(data)

    def field(h):
        return (I*comm(h, lap(h))).expand()

    images = [lap(h) for h in basis]

    if n < 7:
        seed = [j*j+2*j+3 for j in range(m)]
        candidates = [sum((a*b for a, b in zip(seed, basis)), zeros(n))]
    else:
        candidates = regular_candidates(n, d)

    for x in candidates:
        assert x.H*metric == metric*x
        assert all((x*p).trace().expand() == 0 for p in (eye(n), z, up, down))
        lx = lap(x)
        jac = Matrix.hstack(*(coords((I*(comm(x, lh)+comm(h, lx))).expand())
                              for h, lh in zip(basis, images)))
        if jac.det(method="domain-ge") != 0:
            break
    else:
        raise AssertionError("No regular centre")
    inv = jac.inv(method="DM")
    rows = Matrix.hstack(*(h.reshape(n*n, 1) for h in basis))
    dual = Matrix.hstack(*(h.T.reshape(n*n, 1) for h in basis))
    gram = (dual.T*rows).expand()
    assert coords((field(x+basis[0])-field(x-basis[0]))/2) == jac[:, 0]
    a2 = (gram.inv()*inv.T*gram*inv).trace()
    beta = 2*n*(n-1)
    rho2 = 1/(16*beta**2*a2)
    eta2 = rho2/(4*a2)
    assert a2 > 0 and eta2 > 0 and jac*inv == eye(m)
    assert jac*coords(x) == 2*coords(field(x))
    assert Matrix.hstack(*(coords(h) for h in basis)) == eye(m)
    assert 4*beta**2*a2*(x*x).trace().expand() >= 1
    e = basis[0]*min(1, eta2/gram[0, 0])/2
    h = inv*coords(e)
    assert 0 < (h.T*gram*h)[0] <= rho2/4
    # Exercise both first steps at a nonzero spin inside the uniform bound.
    z2 = (z*z).trace()
    x2 = (x*x).trace().expand()
    spin = z*min(1, rho2/(4*z2), eta2/(64*beta**2*x2*z2))
    target = field(x)+e/2
    for sign in (1, -1):
        residual = target-field(sign*x+spin)
        step = sign*inv*coords(residual)
        delta = sum((a*b for a, b in zip(step, basis)), zeros(n))
        assert (delta*delta).trace().expand() <= 169*rho2/256
        assert (I*sign*(comm(x, lap(delta))+comm(delta, lx))).expand() == residual
    return x, metric, basis, inv, rho2, eta2


def fixed_spin(n):
    """Certify fixed-spin ranks at real streams in the rational ladder basis."""
    from sympy import GF
    z = diag(*(2*j-n+1 for j in range(n)))
    up, down = zeros(n), zeros(n)
    metric = [1]
    for j in range(n-1):
        d = (j+1)*(n-1-j)
        up[j+1, j], down[j, j+1] = 1, d
        metric.append(d*metric[-1])

    def lap(x):
        return (comm(z, comm(z, x))/4 +
                (comm(up, comm(down, x))+comm(down, comm(up, x)))/2)

    # Project a Hermitian seed away from trace and all three spins.
    x = zeros(n)
    for j in range(n):
        x[j, j] = j**3
        for k in range(j):
            x[j, k] = (j+1)**2+k+I*(k+1)**2
            x[k, j] = x[j, k].conjugate()*(metric[j]//metric[k])
    for p, dual in [(eye(n), eye(n)), (z, z), (up, down), (down, up)]:
        x -= p*((dual*x).trace()/(dual*p).trace())
    x = x.expand()
    assert x.H*diag(*metric) == diag(*metric)*x
    assert all((g*x).trace() == 0 for g in [eye(n), z, up, down])

    # Stack four linear constraints below the derivative. The rank
    # on their common kernel is the stacked rank minus four.
    def rank(point):
        prime = 1009
        root = 469
        assert (root*root+1) % prime == 0
        lp = lap(point)
        columns, exact = [], []
        constraints = (eye(n), z, up, down)

        def reduce_entry(w):
            real, imag = w.as_real_imag()
            return sum(int(t.p)*pow(int(t.q), -1, prime)*weight
                       for t, weight in [(real, 1), (imag, root)]) % prime
        for j in range(n):
            for k in range(n):
                h = zeros(n)
                h[j, k] = 1
                y = (comm(h, lp)+comm(point, lap(h))).expand()
                col = list(y)+[g[k, j] for g in constraints]
                columns.append([reduce_entry(w) for w in col])
                if n <= 5:
                    direct = (comm(point+h, lap(point+h))-comm(point-h, lap(point-h)))/2
                    assert direct.expand() == y
                    exact.append(col)
        result = DomainMatrix.from_list(columns, GF(prime)).rank()-4
        if n <= 5:
            assert DomainMatrix.from_Matrix(Matrix(exact)).to_field().rank() == result+4
        return result

    actual = rank(x), rank(x+z)
    dim = n*n-4
    assert actual == {3: (0, 4), 4: (5, 11)}.get(n, (dim, dim))
    print("Fixed spin", n, "zero and nonzero ranks", actual)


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
        two_spins(size)
        if size >= 3:
            check(size, planar=True)
    check(3, planar=True, t=Rational(1, 2))
    constrained_limit()
    for size in range(3, 11):
        fixed_spin(size)
    for size in (5, 6, 7, 8):
        inverse_certificate(size)
        print("Verified real inverse certificate at size", size)
    spin_four()
    cartesian()
    print("Cartesian inverse checks passed")
