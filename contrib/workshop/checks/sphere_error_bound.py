"""Exact a posteriori bounds for spherical observations in ladder coordinates."""
from functools import lru_cache

from sympy import I, Matrix, Rational, eye, zeros

from sympy.matrices.exceptions import NonInvertibleMatrixError

from verify_sphere_observation import bracket, ladder


def size(z):
    real, imag = z.expand().as_real_imag()
    return abs(real)+abs(imag)


def flat(x):
    return x.reshape(x.rows**2, 1)[:-1, :]


def unpack(v, n):
    return Matrix(list(v)+[-sum(v[j*n+j] for j in range(n-1))]).reshape(n, n)


def norm(x):
    return max(map(size, flat(x)))


@lru_cache(maxsize=1)
def operators(n):
    up, down, z = ladder(n)
    dim = n*n-1
    basis = [unpack(v, n) for v in eye(dim).columnspace()]

    def lap(x):
        return bracket(z, bracket(z, x))+bracket(up, bracket(down, x))-bracket(z, x)

    inv = Matrix.hstack(*(flat(lap(h)) for h in basis)).inv()
    pre = [unpack(inv[:, j], n) for j in range(dim)]
    gram = Matrix([[(h*g).trace() for g in basis] for h in basis])
    # Omit three acceleration entries paired with spin.
    keep = [j for j in range(dim) if j not in (0, 1, n)]

    def jac(y, v):
        return Matrix.hstack(*(flat(bracket(v, h)+bracket(p, y))
                               for h, p in zip(basis, pre)))

    # Row sums of absolute coefficients over both input slots.
    sensitivity = zeros(dim, 1)
    for h, p in zip(basis, pre):
        sensitivity += jac(h, p).applyfunc(abs)*Matrix.ones(dim, 1)
    return inv, gram, keep, jac, sensitivity


def certify(y, acc, dy, da):
    """Return estimate and error radius, or None if this test is inconclusive."""
    n = y.rows
    if n < 5 or y.shape != (n, n) or acc.shape != y.shape or y.trace() or acc.trace():
        raise ValueError("expected traceless square inputs of common size >= 5")
    if any(Rational(e) != e or e < 0 for e in (dy, da)):
        raise ValueError("use nonnegative rational error limits")
    if any(not all(t.is_Rational for t in z.as_real_imag()) for m in (y, acc) for z in m):
        raise ValueError("use Gaussian rational data")
    inv, gram, keep, jac, sensitivity = operators(n)
    y, acc = y.expand(), acc.expand()
    u, a = flat(y), flat(acc)
    v = inv*u
    system = Matrix.vstack(jac(y, unpack(v, n))[keep, :], u.T*gram, v.T*gram, a.T*gram)
    rhs = Matrix.vstack(a[keep, :], Matrix([0, 0, -(u.T*gram*u)[0]]))
    try:
        inverse = system.inv(method="DM")
    except NonInvertibleMatrixError:
        return None
    g = sum(gram.applyfunc(abs))
    h = sum((inv.T*gram).applyfunc(abs))
    delta = (dy*sensitivity[keep, :]).col_join(Matrix([dy*g, dy*h, da*g]))
    magnitude = inverse.applyfunc(size)
    growth = max(magnitude*delta)
    if growth >= 1:
        return None
    estimate = (inverse*rhs).expand()
    change = 2*dy*sum((gram*u).applyfunc(size))+dy**2*g
    error = Matrix([da]*len(keep)+[0, 0, change])
    radius = (max(magnitude*error)+growth*max(map(size, estimate)))/(1-growth)
    return unpack(estimate, n), radius


def physical_box(y, acc, dy, da):
    """Return (status, physical witness or None) for a closed observation box."""
    enclosure = certify(y, acc, dy, da)
    if enclosure is None:
        return "unknown", None
    x, r = enclosure
    n = y.rows
    inv, _, _, jac, sensitivity = operators(n)
    metric = eye(n)
    for k in range(1, n):
        metric[k, k] = metric[k-1, k-1]*k*(n-k)

    def stream(h):
        return unpack(inv*flat(h), n)

    # Project to the physical form and verify the full forward equations.
    witness = ((x-metric.inv()*x.H*metric)/2).expand()
    p = stream(witness).expand()
    velocity = bracket(p, witness).expand()
    if norm(velocity-y) <= dy:
        acceleration = bracket(stream(velocity).expand(), witness)+bracket(p, velocity)
        if norm(acceleration-acc) <= da:
            return "feasible", witness

    # A physical matrix has imaginary diagonal and weighted conjugate pairs.
    for i in range(n):
        if abs(x[i, i].as_real_imag()[0]) > (n-1 if i == n-1 else 1)*r:
            return "excluded by reality", None
        for j in range(i):
            defect = metric[i, i]*x[i, j]+metric[j, j]*x[j, i].conjugate()
            if size(defect) > (metric[i, i]+metric[j, j])*r:
                return "excluded by reality", None

    # Q(x+h) = Q(x)+J(x)h+Q(h). Test all velocity coordinates.
    rx = stream(x).expand()
    rows = jac(x, rx).applyfunc(size)*Matrix.ones(n*n-1, 1)
    limits = r*rows+r**2*sensitivity/2
    residual = flat(bracket(rx, x)-y)
    if any(size(z) > dy+bound for z, bound in zip(residual, limits)):
        return "excluded by velocity", None
    return "unknown", None


def check(n):
    e, f, z = ladder(n)
    metric = eye(n)
    for k in range(1, n):
        metric[k, k] = metric[k-1, k-1]*k*(n-k)
    b = Matrix(n, n, lambda j, k: (3*j+5*k+1)**2 % 13 + I*((j*j+7*k+2) % 11))
    p = b-metric.inv()*b.H*metric
    p -= eye(n)*p.trace()/n

    def lap(x):
        return (bracket(z, bracket(z, x)) +
                (bracket(e, bracket(f, x))+bracket(f, bracket(e, x)))/2)

    w = lap(p)
    assert w.H*metric == -metric*w
    y = bracket(p, w).expand()
    rem, v = y, zeros(n)
    for ell in range(1, n):
        term = rem/(ell*(ell+1))
        v += term
        rem -= lap(term)
    assert rem == zeros(n)
    acc = (bracket(v, w)+bracket(p, y)).expand()
    assert certify(y, acc, 0, 0) == (w, 0)
    assert certify(zeros(n), zeros(n), 0, 0) is None
    assert certify(y, acc, norm(y), norm(acc)) is None
    eps = Rational(1, 10**12)
    if n == 5:
        # Perturb an omitted acceleration entry without changing tr(AW).
        noise = zeros(n)
        noise[0, 1] = eps
        noise[1, 0] = (-eps*w[1, 0]/w[0, 1]).expand()
        assert physical_box(y, acc+noise, 0, norm(noise)) == ("feasible", w)
        assert physical_box(y, 2*acc, eps, eps) == ("excluded by velocity", None)
        assert physical_box(-y, -I*acc, eps, eps) == ("excluded by reality", None)
        assert physical_box(zeros(n), zeros(n), 0, 0) == ("unknown", None)
        print("Physical witness, two exclusions and inconclusive case passed", flush=True)
    # Include the last reconstructed diagonal and a complex off-diagonal.
    dy = unpack(Matrix([eps]*(n*n-1)), n)
    da = unpack(Matrix([2*I*eps]*(n*n-1)), n)
    for u, a in ((dy, zeros(n)), (zeros(n), da), (dy, da)):
        estimate, radius = certify(y+u, acc+a, norm(u), norm(a))
        actual = norm(estimate-w)
        assert 0 < actual <= radius < norm(w)
        diff = estimate-w
        physical_sq = (metric.inv()*diff.H*metric*diff).trace().expand()
        factor_sq = sum(metric[j, j]/metric[k, k] for j in range(n) for k in range(n))
        assert physical_sq <= (factor_sq-1+(n-1)**2)*radius**2
        print(n, "error %.3g <= bound %.3g" % (actual, radius), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for order in (5, 6):
        check(order)
