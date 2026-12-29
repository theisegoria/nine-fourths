"""Exact rank checks for SPHERE_OBSERVATION.md. Requires SymPy. Pass --unitary for an additional NumPy test."""
from sympy import Matrix, Rational, diag, eye, zeros
from sympy.polys.matrices import DomainMatrix


def bracket(a, b):
    return a*b-b*a


def rank(m):
    return DomainMatrix.from_Matrix(m).to_field().rank()


def ladder(n):
    # Similarity over C, with raising entries scaled to one.
    up, down = zeros(n), zeros(n)
    z = diag(*(j-Rational(n-1, 2) for j in range(n)))
    for j in range(n-1):
        up[j+1, j], down[j, j+1] = 1, (j+1)*(n-1-j)
    assert bracket(up, down) == 2*z

    return up, down, z


def traces():
    # Degree at most fourteen. Fifteen evaluations certify each identity.
    for n in range(2, 17):
        e, f, z = ladder(n)
        # Clear denominators in the squared projection onto [B,Z].
        # The resulting polynomial has degree at most fourteen.
        b = z*(e+f)+(e+f)*z
        d = 20*z**3-(3*n*n-7)*z
        g, h = bracket(b, z), bracket(b, d)/2
        assert 35*(g*h).trace()**2 == -48*(n*n-9)*(g*g).trace()*(d*d).trace()
        a, b = e**2, z*f+f*z
        c = bracket(f, bracket(f, e**3))
        basis = [a, z*e+e*z, 3*z*z-Rational(n*n-1, 4)*eye(n), b, f**2]
        p3 = n*(n*n-1)*(n*n-4)*(n*n-9)
        p4 = p3*(n*n-16)
        u, v, w = Rational(p4*(n*n-36), 77), Rational(4*p4, 105), Rational(-6*p3, 35)
        expected = [u, v, w, -u, -2*v]
        for k, h, value in zip((3, 2, 1, 3, 2), basis, expected):
            assert ((a+b)**k*bracket(c, h)).trace() == value
        for t in (1, 2):
            rows = [Matrix([((a+t*b)**k*bracket(c, h)).trace() for h in basis]).T
                    for k in (1, 2, 3)]
            assert Matrix.vstack(*rows) == Matrix([
                [0, 0, t*w, 0, 0],
                [0, t*t*v, 0, 0, -2*t*v],
                [t**3*u, 0, 0, -t*t*u, 0]])
    print("Trace polynomial certificates passed")


def unitary_probes():
    """Numerical checks of the randomized designs in the physical basis."""
    import numpy as np

    rng = np.random.default_rng(202)
    for n in (5, 8, 12):
        ident = np.eye(n)
        z = np.diag(np.arange(n)-(n-1)/2)
        e = np.diag(np.sqrt(np.arange(1, n)*np.arange(n-1, 0, -1)), -1)
        axes = [(e+e.T)/2, (e-e.T)/(2j), z]

        def ad(a):
            return np.kron(a, ident)-np.kron(ident, a.T)

        lap = sum(ad(a)@ad(a) for a in axes)
        values, vecs = np.linalg.eigh(lap)
        tr = vecs[:, 1:]
        inv = (tr/values[1:])@tr.conj().T
        probes = [1j*a/np.linalg.norm(a) for a in axes]
        channel = np.zeros_like(lap)
        for _ in range(2):
            q, r = np.linalg.qr(rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)))
            u = q*(r.diagonal()/abs(r.diagonal()))
            op = np.kron(u, u.conj())
            channel += (op+op.conj().T)/4
            for part in ((u-u.conj().T)/2, 1j*(u+u.conj().T)/2):
                t = (part-ident*np.trace(part)/n)/np.sqrt(n)
                assert np.linalg.norm(t) <= 1+1e-12
                probes.append(t)
        gap = 1-np.linalg.eigvalsh(tr.conj().T@channel@tr)[-1]
        assert gap > 0.05

        def stream(t):
            return (inv@t.ravel()).reshape(n, n)

        def field(t):
            return stream(t)@t-t@stream(t)

        def solve(offsets):
            system = np.vstack([(ad(stream(t))-ad(t)@inv)@tr for t in offsets])
            w = 1j*z+e-e.T+1j*(z@z-ident*np.trace(z@z)/n)
            rhs = np.concatenate([(field(w+t)-field(w)-field(t)).ravel() for t in offsets])
            x, _, rank, singular = np.linalg.lstsq(system, rhs, rcond=None)
            assert rank == n*n-1 and np.linalg.norm(tr@x-w.ravel()) < 1e-9
            gain = singular[-1]*n**(7/6)
            assert gain > 0.05
            return gain

        gain = solve(probes)
        print(f"N={n} numerical unitary gap {gap:.4f}, scaled gain {gain:.4f}")

        # Project a real isotropic Gaussian in complex matrix space.
        random = np.random.default_rng(500+n)
        raw = random.normal(size=(n, n))+1j*random.normal(size=(n, n))
        t = (raw-raw.conj().T)/(4*n)
        t -= np.trace(t)*ident/n
        assert np.linalg.norm(t) <= 1
        # A smaller cutoff here keeps the low space proper at test sizes.
        cutoff = int(np.ceil(n**(1/3)))
        low = tr[:, :cutoff*(cutoff+2)]
        low_gain = np.linalg.svd(ad(t)@low, compute_uv=False)[-1]*np.sqrt(n)
        assert low_gain > 0.05
        gain = solve(probes[:3]+[t])
        print(f"N={n} Gaussian low gain {low_gain:.4f}, scaled gain {gain:.4f}")

        # Project the random responses off the range of all three axes.
        draws = [t]
        for _ in range(2):
            raw = random.normal(size=(n, n))+1j*random.normal(size=(n, n))
            part = (raw-raw.conj().T)/(4*n)
            draws.append(part-np.trace(part)*ident/n)
        assert max(map(np.linalg.norm, draws)) <= 1
        axis = np.vstack([(ad(stream(a))-ad(a)@inv)@tr for a in probes[:3]])
        u, s, _ = np.linalg.svd(axis, full_matrices=False)
        assert sum(s > 1e-10) == n*n-4
        q = u[:, :n*n-4]
        blocks = q.reshape(3, n*n, -1)
        partial = sum(block@block.conj().T for block in blocks)
        assert np.linalg.norm(partial-tr[:, 3:]@tr[:, 3:].conj().T) < 1e-9
        stack = np.vstack([ad(a)@low for a in draws])
        residual = stack-q@(q.conj().T@stack)
        projected = np.linalg.svd(residual, compute_uv=False)[-1]*np.sqrt(n)
        assert projected > 0.05
        mixed = [(a+b)/2 for a, b in zip(probes[:3], draws)]
        print(f"N={n} projected gain {projected:.4f}, mixed scaled gain {solve(mixed):.4f}")

        # Remove the z axis. Check the partial trace of the range
        # projector against every ladder eigenvalue, including spin.
        u, s, _ = np.linalg.svd(axis[:2*n*n], full_matrices=False)
        assert sum(s > 1e-10) == n*n-4
        q = u[:, :n*n-4]
        blocks = q.reshape(2, n*n, -1)
        partial = sum(block@block.conj().T for block in blocks)
        expected = [0.0]*4
        for ell in range(2, n):
            lam = ell*(ell+1)
            for m in range(-ell, ell+1):
                expected.append(sum((lam-m*r)/(2*(lam-r*r))
                                    for r in (m-1, m+1) if abs(r) <= ell))
        assert np.allclose(np.linalg.eigvalsh(partial), sorted(expected))
        assert max(expected) == 1.5
        stack = stack[:2*n*n]
        residual = stack-q@(q.conj().T@stack)
        projected = np.linalg.svd(residual, compute_uv=False)[-1]*np.sqrt(n)
        assert projected > 0.01
        ell = int(np.ceil(n**0.4))
        high = np.linalg.matrix_power(e, ell)
        witness = (high-high.T)/np.linalg.norm(high-high.T)
        axial = np.linalg.norm(axis[:2*n*n]@tr.conj().T@witness.ravel())
        assert np.isclose(axial, np.sqrt(ell)*(0.5-1/(ell*(ell+1)))/np.linalg.norm(z))
        scaled = solve(mixed[:2])*n**(13/10-7/6)
        print(f"N={n} two-axis projected gain {projected:.4f}, scaled gain {scaled:.4f}")


def extreme_weight_bounds():
    """Integer certificates for the norm of a normalized ladder power."""
    from math import comb, factorial

    for n in range(4, 129):
        for ell in range(2, n):
            weights = [comb(j+ell, ell)*comb(n-1-j, ell) for j in range(n-ell)]
            assert sum(weights) == comb(n+ell, 2*ell+1)
            assert weights[(n-ell-1)//2] == max(weights)
            if ell**3 <= n**2:
                # Squared operator product divided by the largest
                # squared ladder entry. Verify the factor two bound.
                assert n**(2*ell) <= 2*4**ell*factorial(ell)**2*max(weights)
            if 2*ell <= n:
                # Largest atom of the beta-binomial law, squared bound.
                assert (n-ell)**2*max(weights)**2 <= 9*ell*sum(weights)**2
    print("Ladder powers, product and beta-binomial bounds through 128 passed")


def oscillating_diagonal():
    # Numerical cross-check only. Use first differences of the centred
    # stream independently of the factored expression in the proof.
    from cmath import exp
    from math import sqrt

    for n in (8, 9, 16, 27, 64, 125, 256, 512):
        theta = n**(-2/3)
        p = [exp(1j*theta*j) for j in range(n)]
        mean = sum(p)/n
        p = [x-mean for x in p]
        flux = [(j+1)*(n-1-j)*(p[j]-p[j+1]) for j in range(n-1)]
        flux.append(0)
        w = [flux[j]-flux[j-1] for j in range(n)]
        assert abs(sum(w)) < 1e-8
        assert max(abs(w[j]-w[j-1]) for j in range(1, n)) <= 5
        assert max(sum(f(x)**2 for x in w) for f in
                   (lambda x: x.real, lambda x: x.imag)) >= (n**(7/6)/(16*sqrt(2)))**2
    print("Numerical diagonal obstruction checks through N=512 passed")


def check(n):
    up, down, z = ladder(n)

    def lap(x):
        return (bracket(z, bracket(z, x)) +
                (bracket(up, bracket(down, x))+bracket(down, bracket(up, x)))/2)

    def flat(x):
        return x.reshape(n*n, 1)[:-1, :]

    def unpack(v):
        return Matrix(list(v)+[-sum(v[j*n+j] for j in range(n-1))]).reshape(n, n)

    basis = [unpack(v) for v in eye(n*n-1).columnspace()]
    matrix = Matrix.hstack(*(flat(lap(h)) for h in basis))
    inv = matrix.inv()

    def stream(w):
        return unpack(inv*flat(w))

    def jac(w):
        p = stream(w)
        return Matrix.hstack(*(flat(bracket(stream(h), w)+bracket(p, h)) for h in basis))

    def field(w):
        return bracket(stream(w), w)

    def observations(w):
        y = field(w)
        a = unpack(jac(w)*flat(y))
        j = unpack(jac(w)*flat(a))+2*field(y)
        stacked = jac(y).col_join(jac(a))
        rhs = flat(a).col_join(flat(j-2*field(y)))
        assert stacked*flat(w) == rhs
        return stacked, rhs

    w = Matrix(n, n, lambda j, k: ((17*j+31*k+7*j*k+11)**3 % 101)-50)
    w[-1, -1] -= w.trace()
    # Complex coordinates after similarity. In the physical basis the
    # stream probes are i*z and up-down+i*b, both skew-Hermitian.
    from sympy import I
    x = up-down
    b = z*(up+down)+(up+down)*z
    assert lap(b) == 6*b and lap(x) == 2*x
    assert bracket(x, z*z) == -b and (b*b).trace() > 0
    spin_action = Matrix.hstack(*(flat(bracket(b, s)) for s in (z, up, down)))
    assert rank(spin_action) == 3
    # The physical adjoint after ladder similarity exchanges up and down.
    # On skew-Hermitian inputs and responses use -Tr(AB) for the metric.
    def gram(vectors):
        return Matrix([[-(p*q).trace().expand() for q in vectors] for p in vectors])

    spins = [I*(up+down)/2, x/2, I*z]
    actions = [bracket(I*b, s) for s in spins]
    assert gram(spins) == eye(3)*Rational(n*(n*n-1), 12)
    assert gram(actions) == diag(1, 4, 1)*Rational(n*(n*n-1)*(n*n-4), 15)
    h, k = 2*I*z, 2*x+6*I*b
    # Check the hard state against offsets with nonorthogonal spin
    # parts and a shared high-degree contribution.
    ell = max(2, (n+1)//2)
    v = up**ell-down**ell
    assert lap(v) == ell*(ell+1)*v and field(v) == zeros(n)
    # Reflection splitting in degree two. Orthogonal columns let us
    # bound the squared operator norm by the sum of squared gains.
    even = [I*(up**2+down**2), up**2-down**2, I*(z*z-eye(n)*(z*z).trace()/n)]
    odd = [I*b, z*x+x*z]
    metric = gram(even+odd)
    assert metric.is_diagonal() and all(d > 0 for d in metric.diagonal())
    for probes, scale in ((even, ell), (odd, ell**2)):
        total = 0
        for probe in probes:
            assert lap(probe) == 6*probe
            response = (field(probe+v)-field(probe)).expand()
            assert response == ((Rational(1, 6)-Rational(1, ell*(ell+1)))*
                                bracket(probe, v)).expand()
            total += gram([response])[0, 0]/gram([probe])[0, 0]
        assert 0 <= total*n**3 <= 1000*scale*gram([v])[0, 0]
        assert (total == 0) == (ell == 2)
    print(f"N={n} quadrupole reflection bounds passed")
    # Reversal-transpose fixes both ladders also in this similarity.
    def reflect(a):
        return a.T[::-1, ::-1]

    assert reflect(up) == up and reflect(down) == down and reflect(z) == -z
    assert reflect(stream(w)) == stream(reflect(w))
    delta_even = bracket(up, stream(w+reflect(w)))
    assert delta_even != zeros(n) and reflect(delta_even) == -delta_even
    diff = bracket(up, delta_even)
    for i in range(n-1):
        for j in range(n-1):
            assert diff[i+1, j] == delta_even[i, j]-delta_even[i+1, j+1]
    for r in range(ell):
        s = ell-1-r
        shifted = zeros(n)
        for i in range(n-r):
            for j in range(s, n):
                shifted[i+r, j-s] = delta_even[i, j]
        assert shifted == up**r*delta_even*up**s
    print(f"N={n} reflection localization identities passed")
    if n >= 4:
        # A ladder similarity multiplies an entry on band m by
        # a product (or reciprocal product) of raising steps. The
        # two middle factors agree by reflection of the step list.
        def middle(a, m):
            lo, hi = max(0, -m), min(n-1, n-1-m)
            j = (lo+hi)//2
            k = lo+hi-j
            return ((a[j+m, j]+a[k+m, k])/2).expand()

        zeta = 2*z/n
        kappa = Rational(4 if n % 2 else 1, n*n)
        cubic = zeta**3-kappa*zeta
        degree3 = zeta**3-Rational(3*n*n-7, 5*n*n)*zeta
        assert degree3 != zeros(n) and lap(degree3) == 12*degree3
        assert lap(cubic-degree3) == 2*(cubic-degree3)
        band = bracket(up, cubic)
        assert middle(bracket(up, zeta), 1) == -Rational(2, n)
        for j in range(n-1):
            u = j+1-Rational(n, 2)
            assert band[j+1, j] == -Rational(2, n)*(
                Rational(4, n*n)*(3*u*u+Rational(1, 4))-kappa)
            if abs(u) <= Rational(1, 2):
                assert band[j+1, j] == 0
        assert band != zeros(n)
        for probe in (I*((up+down)/n+cubic), x/n):
            assert stream(lap(probe)) == probe
            delta = bracket(up, probe)
            assert all(middle(delta, m) == 0 for m in range(1-n, n))
        print(f"N={n} cubic midpoint identities passed")
    # Check the telescoping identity against a dense stream.
    for generator in (up, down):
        delta = bracket(generator, stream(w))
        assert bracket(generator**ell, stream(w)) == sum(
            (generator**r*delta*generator**(ell-1-r) for r in range(ell)), zeros(n))
    tail = up**(n-1)-down**(n-1)
    for axis_part in (x, x+I*(up+down)):
        offset = axis_part+tail
        response = (field(offset+v)-field(offset)).expand()
        assert response == (field(offset)-field(offset-v)).expand()
        coeff = Rational(1, 2)-Rational(1, ell*(ell+1))
        assert response == (coeff*bracket(axis_part, v) +
                            (Rational(1, n*(n-1))-Rational(1, ell*(ell+1)))*
                            bracket(tail, v)).expand()
    first, second = jac(h), jac(k)
    assert rank(first) == n*n-n-2
    unresolved = Matrix.hstack(*first.nullspace())
    assert rank(second*unresolved) == n+1
    diagonal = []
    for degree in range(2, n):
        d = up**degree
        for _ in range(degree):
            d = bracket(down, d)
        assert d.is_diagonal() and d != zeros(n)
        assert lap(d) == degree*(degree+1)*d
        diagonal.append(I*d)
    restricted = spins+diagonal
    response = [(field(k+t)-field(k)-field(t)).expand() for t in restricted]
    gap = 3*gram(response)-16*gram(restricted)
    assert gap[:, 3] == zeros(n+1, 1)
    keep = [i for i in range(n+1) if i != 3]
    assert gap[keep, keep].is_positive_definite
    print(f"N={n} sharp squared gain 16/3 on first kernel passed")
    # Degree-weighted output metric is <Y,L^-1 Y>.
    balanced = 2*x+6*I*b/n
    assert gram([balanced])[0, 0] <= 4*n**3
    images = [(field(balanced+t)-field(balanced)-field(t)).expand()
              for t in restricted]
    streams = [stream(y).expand() for y in images]
    weighted = Matrix([[-(p*q).trace().expand() for q in streams] for p in images])
    assert (4*weighted-gram(restricted)).is_positive_definite
    print(f"N={n} balanced weighted gain above 1/2 passed")
    # Trace of the squared response in a nonorthogonal ladder basis.
    # The inverse trace metric contracts the two probe indices.
    if n <= 6:
        metric = gram(basis)
        dual = metric.inv()
        for ell in range(1, n):
            v = up**ell-down**ell
            lam = ell*(ell+1)
            j = jac(v)
            avg = (dual*j.T*metric*j).trace()/((n*n-1)*gram([v])[0, 0])
            spin = Rational(lam, 1)*(Rational(1, 2)-Rational(1, lam))**2
            spin /= gram([I*z])[0, 0]
            assert avg + spin >= Rational(1, 16*n**2)/n**Rational(1, 3)
            if ell == 1:
                assert avg == sum((2*l+1)*l*(l+1)*
                                  (Rational(1, 2)-Rational(1, l*(l+1)))**2
                                  for l in range(1, n))/(3*gram([I*z])[0, 0]*(n*n-1))
        print(f"N={n} all-degree response averages passed")
    active = first.col_join(second)
    data = Matrix.vstack(*(flat(field(w+t)-field(w)-field(t)) for t in (h, k)))
    assert (active*flat(w)-data).expand() == zeros(2*(n*n-1), 1)
    if n <= 4:
        assert active.gauss_jordan_solve(data.expand())[0] == flat(w)
    # A single fixed translate cannot distinguish opposite kernel states.
    v = z
    assert v != zeros(n) and (field(v+h)-field(-v+h)).expand() == zeros(n)
    print(f"N={n} active rank {n*n-1} and single-probe collision passed")

    stacked, rhs = observations(w)
    y = field(w)
    if n == 3:
        assert rank(jac(y)) == 3
        print("N=3 spin rank 3")
        return
    if n == 4:
        # Degree-three output of J(y) sees spin alone.
        spin = Matrix([[(g*h).trace() for h in basis] for g in (up, down, z)])
        keep = (matrix-2*eye(15))*(matrix-6*eye(15))
        assert rank(keep*jac(y)) == rank((keep*jac(y)).col_join(spin)) == 3
        # The degree-three velocity equation is linear once spin is known.
        linear = spin.col_join(jac(y)).col_join(keep*jac(w))
        assert rank(linear) == 14
        direction, = linear.nullspace()
        h = unpack(direction)
        assert lap(h) == 6*h and field(h) == zeros(n)
        assert jac(w)*direction != zeros(15, 1)
        assert rank(jac(w).col_join(jac(y)).col_join(spin)) == 15
        a = unpack(jac(w)*flat(y))
        j = unpack(jac(w)*flat(a))+2*field(y)
        assert rank(stacked.col_join(jac(j))) == 15
        print("N=4 spin, local and fourth-order ranks 3, 15 and 15")
        return
    # On the affine acceleration fibre, solve simultaneously for the
    # three parameters and their six quadratic monomials.
    kernel = jac(y).nullspace()
    assert len(kernel) == 3
    directions = [unpack(k) for k in kernel]
    quadcols = Matrix.hstack(*(jac(u)*flat(v) for i, u in enumerate(directions)
                               for v in directions[i:]))
    base = w+directions[0]-2*directions[1]+3*directions[2]
    linear = jac(base)*Matrix.hstack(*kernel)
    lift = linear.row_join(quadcols)
    assert rank(lift) == 9
    params = Matrix([-1, 2, -3, Rational(1, 2), -2, 3, 2, -6, Rational(9, 2)])
    assert lift*params == flat(y-field(base))
    assert jac(y)*flat(base) == flat(unpack(jac(w)*flat(y)))
    print("N =", n, "lift rank 9")
    if n > 8:
        return
    assert rank(stacked) == n*n-1
    print("N =", n, "stack rank", n*n-1)
    quad = up**2, down**2, z*up+up*z, z*down+down*z
    assert (2*bracket(*quad[:2])+bracket(*quad[2:]) == (2*n*n-8)*z)
    assert bracket(up**3, quad[2]) == -6*up**4
    weights = []
    for degree in (2, 3):
        h = up**degree
        for m in range(degree, -degree-1, -1):
            assert lap(h) == degree*(degree+1)*h and bracket(z, h) == m*h
            if m and (degree == 2 or abs(m) == 3):
                weights.append(jac(h))
            h = bracket(down, h)
    assert rank(Matrix.vstack(*weights)) == n*n-1
    # Recursively generate derivatives from W'=Q(W), then check
    # the reconstruction equations by independent polarization.
    from math import comb
    ws = [w, y]
    for k in range(1, 7):
        known = zeros(n)
        for i in range(1, k):
            u, v = ws[i], ws[k-i]
            known += comb(k, i)*(field(u+v)-field(u)-field(v))/2
        nxt = sum((comb(k, i)*bracket(stream(ws[i]), ws[k-i])
                   for i in range(k+1)), zeros(n))
        assert jac(ws[k])*flat(w) == flat(nxt-known)
        ws.append(nxt)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    import sys
    if '--unitary' in sys.argv:
        unitary_probes()
    extreme_weight_bounds()
    traces()
    oscillating_diagonal()
    for size in range(3, 10):
        check(size)
