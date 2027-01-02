"""Check the polar pair in docs/SPHERE_POLAR_PAIR.md. Requires SymPy and NumPy.

The link and Laplacian identities are exact. The polar profile, auxiliary
map pairing and seeded three-velocity reconstructions use floating point.
"""
import numpy as np
import sympy as sp


def exact_links():
    a, b, x, y = sp.symbols("a b x y", real=True)
    u, v = a*x-b*y, a*y-b*x
    assert sp.expand(a*u+b*v-(a*a-b*b)*x) == 0
    assert sp.expand(b*u+a*v-(a*a-b*b)*y) == 0
    assert sp.expand(u*u+v*v-2*a*b*(x-y)**2-(a-b)**2*(x*x+y*y)) == 0
    # The endpoint bump has exactly the mass used to enforce F(1)=0.
    assert sp.integrate((1-2*x)**4, (x, 0, sp.Rational(1, 2))) == sp.Rational(1, 10)
    for n in range(3, 10):
        # A general real multiple of each raising weight, including endpoints.
        r = sp.symbols(f"r0:{n-1}")
        s = [sp.sqrt((i+1)*(n-1-i)) for i in range(n-1)]
        e, weighted = sp.zeros(n), sp.zeros(n)
        for i in range(n-1):
            e[i+1, i], weighted[i+1, i] = s[i], s[i]*r[i]
        z = sp.diag(*(i-sp.Rational(n-1, 2) for i in range(n)))

        def bracket(p, q):
            return p*q-q*p

        lap = bracket(z, bracket(z, weighted))
        for p in (e, e.T):
            lap += bracket(p, bracket(p.T, weighted))/2
        g = [0]+[t*t*f for t, f in zip(s, r)]+[0]
        expected = sp.zeros(n)
        for i in range(n-1):
            expected[i+1, i] = s[i]*(2*g[i+1]-g[i]-g[i+2])
        assert (lap-expected).expand() == sp.zeros(n)
        # Check each U,V component independently, including virtual links.
        state = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"w_{i}_{j}"))
        first = bracket(weighted, state)
        second = bracket(weighted.T, state)
        q = [t*f for t, f in zip(s, r)]+[0]

        def entry(mat, i, j):
            return mat[i, j] if 0 <= i < n and 0 <= j < n else 0

        for i in range(-1, n):
            for j in range(-1, n):
                left = entry(state, i, j)
                right = entry(state, i+1, j+1)
                assert entry(first, i+1, j) == q[i]*left-q[j]*right
                assert entry(second, i, j+1) == q[i]*right-q[j]*left
    print("Exact link identities and symbolic Laplacians at N=3..9 passed")


def profile(t, points, order):
    """Integrate F' on intervals split near the turning point."""
    a, h = t*t, t**8
    # Treat the cap bump exactly. Resolve the R powers at dyadic radii.
    knots = [0.0, 1.0, a]
    r = h
    while r < 1:
        knots.extend([max(0., a-r), min(1., a+r)])
        r *= 2
    grid, loc = np.unique(np.r_[points, knots], return_inverse=True)
    u, wt = np.polynomial.legendre.leggauss(order)
    width = np.diff(grid)
    x = grid[:-1, None]+(u+1)*width[:, None]/2
    deriv = a*(a+x)**(-5/6)*(a-x)*np.hypot(x-a, h)**(-2/3)
    base = np.r_[0., np.cumsum((deriv@wt)*width/2)]
    c0 = -10*base[-1]/a
    height = base+c0*a/10*(1-np.maximum(1-2*grid/a, 0.)**5)
    assert c0 > 0 and np.all(height[1:-1] > 0)
    assert max(abs(height[0]), abs(height[-1])) < 1e-12
    assert grid[height.argmax()] == a
    height[-1] = 0.
    return height[loc[:len(points)]]


def check_profile():
    for t in (0.5, 0.25, 0.125):
        points = np.linspace(0., 1., 65)
        assert np.allclose(profile(t, points, 20), profile(t, points, 40),
                           rtol=1e-9, atol=1e-12)
    print("Numerical polar profile checks passed at t=1/2, 1/4, 1/8")


def cancellation_map(q, n, t):
    """Construct D on row-major coordinates. q[-1] and q[n-1] are zero."""
    out = np.zeros((n*n, 2*n*n))
    for i, j in np.ndindex(n, n):
        now = q[i]**2-q[j]**2
        prev = q[i-1]**2-q[j-1]**2
        if min(abs(now), abs(prev)) < 1e-4*(n*t)**2:
            continue
        row = out[n*i+j]
        if i+1 < n:
            row[n*(i+1)+j] = n*t*q[i]/now
        if j+1 < n:
            row[n*n+n*i+j+1] = n*t*q[j]/now
        if j:
            row[n*i+j-1] = -n*t*q[j-1]/prev
        if i:
            row[n*n+n*(i-1)+j] = -n*t*q[i-1]/prev
    return out


def check_pairing(test, lam, p, ad):
    """Compare trace formulas on matrix units and on the real noise basis."""
    n = len(lam)
    size = n*n
    coeff = (lam[:, None]+lam).ravel()
    # Rotate the two inputs to the B, B† basis. Each block below has
    # one column per elementary input and one row per tested output.
    direct = -ad(p)*coeff
    tested = test[:, :size]@direct
    other = test[:, size:]@direct
    aux = np.zeros_like(tested)
    pairing = 0j
    # Use all nonzero rows here to test the finite algebraic identity.
    for r in range(1, n):
        for s in range(n):
            out = (r-1)*n+s
            c = test[out, r*n+s]
            if c == 0:
                continue
            for b in range(n):
                if b != s-1:
                    aux[out, r*n+b] = lam[b]**2*p[b, s]/((lam[r]+lam[b])*c)
                    pairing += lam[b]**2*abs(p[b, s])**2
            pairing -= lam[s]**2*p[s, s].conjugate()*p[r, r]
    assert np.isclose(np.vdot(aux, tested), pairing) and pairing.real > 0

    # A real orthonormal skew-Hermitian basis, including iI in its span.
    eye = np.eye(n)
    basis = [1j*np.outer(row, row) for row in eye]
    for i in range(n):
        for j in range(i):
            unit = np.zeros((n, n))
            unit[i, j] = 1/np.sqrt(2)
            basis.extend([unit-unit.T, 1j*(unit+unit.T)])
    basis = np.array(basis).reshape(size, size).T
    assert np.allclose(basis.conj().T@basis, np.eye(size))
    # Invert the change from B,B† to the two physical streams.
    real_first = (tested-other)@basis/np.sqrt(2)
    real_second = -1j*(tested+other)@basis/np.sqrt(2)
    first_aux = aux@basis/np.sqrt(2)
    assert np.isclose(np.vdot(first_aux, real_first)
                      + np.vdot(-1j*first_aux, real_second), pairing)


def numerical(n):
    rng = np.random.default_rng(202+n)
    eye = np.eye(n)
    norm = np.linalg.norm
    # The uncapped asymptotic formula has a negative bump at small N.
    t = min(0.5, n**(-1/23))
    x = np.arange(1, n+1)/n
    q = n*np.sqrt(profile(t, x, 32))
    lam = 1+(t*t/np.hypot(x-t*t, t**8))**(2/3)
    s = n*np.sqrt(x*(1-x))
    e = np.diag(s[:-1], -1)
    b = np.diag(q[:-1], -1)
    axes = [(e+e.T)/2, (e-e.T)/(2j), np.diag(x*n-(n+1)/2)]

    def ad(x):
        return np.kron(x, eye)-np.kron(eye, x.T)

    lap = sum(ad(x)@ad(x) for x in axes)
    values, basis = np.linalg.eigh(lap)
    tr = basis[:, 1:]
    inv = (tr/values[1:])@tr.conj().T

    def stream(x):
        return (inv@x.ravel()).reshape(n, n)

    def field(x):
        p = stream(x)
        return p@x-x@p

    # Compare dense commutators with all local energy blocks including
    # the virtual links, and check annihilation on every matrix unit.
    stack = np.vstack([ad(b), ad(b.T)])
    test = cancellation_map(q, n, t)
    assert norm(test@stack) < 1e-9
    active = (norm(test, axis=1) > 0).reshape(n, n)
    assert all(active[edge].any() and active[:, edge].any() for edge in (0, -1))
    energy = np.zeros((n*n, n*n))
    for i in range(-1, n):
        for j in range(-1, n):
            x = n*i+j if min(i, j) >= 0 else None
            y = n*(i+1)+j+1 if max(i, j) < n-1 else None
            for r in (x, y):
                if r is not None:
                    energy[r, r] += q[i]**2+q[j]**2
            if x is not None and y is not None:
                energy[x, y] = energy[y, x] = -2*q[i]*q[j]
    assert np.allclose(stack.T@stack, energy)

    # Reconstruct from the actual three velocities, including the mixed
    # probes' quadratic self-interaction, with a seeded physical state.
    def gaussian():
        raw = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n))
        skew = (raw-raw.conj().T)/2
        skew *= (lam[:, None]+lam)/(256*n)
        return skew-np.trace(skew)*eye/n

    streams = [(b-b.T)/np.sqrt(2), 1j*(b+b.T)/np.sqrt(2)]
    det = [(lap@h.ravel()).reshape(n, n)/n**1.5 for h in streams]
    a = 1+max(map(norm, det))
    draws = [gaussian(), gaussian()]
    offsets = [(d/a+g)/2 for d, g in zip(det, draws)]
    assert max(map(norm, draws+offsets)) <= 1
    system = np.vstack([(ad(stream(d))-ad(d)@inv)@tr for d in offsets])
    state = 32*gaussian()
    check_pairing(test, lam, state, ad)
    rhs = np.concatenate([(field(state+d)-field(state)-field(d)).ravel()
                          for d in offsets])
    result, _, rank, singular = np.linalg.lstsq(system, rhs, rcond=None)
    assert rank == n*n-1 and norm(tr@result-state.ravel()) < 1e-9
    gain = singular[-1]*n**(55/46)
    assert gain > 1e-4
    print(f"N={n} numerical pairing and reconstruction passed, scaled gain {gain:.4f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    exact_links()
    check_profile()
    for size in (5, 8, 12):
        numerical(size)
