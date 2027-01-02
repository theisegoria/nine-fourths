"""Exact two-derivative inverse in rational ladder coordinates. Requires SymPy."""
from sympy import I, Matrix, diag, eye, zeros
from sympy.polys.matrices import DomainMatrix

from verify_sphere_observation import bracket, ladder


def solve(matrix, rhs, free=0):
    """Return a particular solution and a basis for the homogeneous kernel."""
    reduced, pivots = DomainMatrix.from_Matrix(matrix.row_join(rhs).expand()).rref()
    reduced = reduced.to_Matrix()
    if matrix.cols in pivots:
        raise ValueError("inconsistent observations")
    missing = [j for j in range(matrix.cols) if j not in pivots]
    if len(missing) != free:
        raise ValueError("outside the generic rank chart")
    answer = zeros(matrix.cols, 1+free)
    for i, j in enumerate(pivots):
        answer[j, 0] = reduced[i, -1]
        for k, col in enumerate(missing):
            answer[j, k+1] = -reduced[i, col]
    for k, col in enumerate(missing):
        answer[col, k+1] = 1
    return [answer[:, j] for j in range(1+free)]


def recover(y, acc):
    """Recover a generic complexified state from exact W' and W'' matrices."""
    n = y.rows
    if n < 4 or y.shape != (n, n) or acc.shape != y.shape:
        raise ValueError("expected equal square matrices of size at least four")
    y, acc = y.expand(), acc.expand()
    if y.trace() or acc.trace():
        raise ValueError("expected traceless observations")
    spins = ladder(n)
    up, down, z = spins
    dim = n*n-1

    def flat(x):
        return x.reshape(n*n, 1)[:-1, :]

    def unpack(v):
        return Matrix(list(v)+[-sum(v[j*n+j] for j in range(n-1))]).reshape(n, n)

    def lap(x):
        return (bracket(z, bracket(z, x)) +
                (bracket(up, bracket(down, x))+bracket(down, bracket(up, x)))/2)

    basis = [unpack(v) for v in eye(dim).columnspace()]
    op = Matrix.hstack(*(flat(lap(h)) for h in basis))
    inv = op.inv()

    def stream(x):
        return unpack(inv*flat(x))

    def field(x):
        return bracket(stream(x), x).expand()

    def jac(x):
        p = stream(x)
        return Matrix.hstack(*(flat(bracket(p, h)+bracket(stream(h), x)) for h in basis))

    def pair(rows):
        return Matrix([[(g*h).trace() for h in basis] for g in rows])

    j = jac(y)
    if n == 4:
        project = (op-2*eye(dim))*(op-6*eye(dim))
        spin_basis = Matrix.hstack(*(flat(g) for g in spins))
        coeff, = solve(project*j*spin_basis, project*flat(acc))
        s = spin_basis*coeff
        rows = Matrix.vstack(j, pair(spins), project*jac(unpack(s)))
        rhs = Matrix.vstack(flat(acc), pair(spins)*s, project*flat(y))
    else:
        rows = j.col_join(pair((y, stream(y))))
        rhs = flat(acc).col_join(zeros(2, 1))

    base, direction = solve(rows, rhs, free=1)
    x, d = unpack(base), unpack(direction)
    slope = jac(x)*direction
    quad = flat(field(d))
    residual = flat(y-field(x))
    if quad == zeros(dim, 1):
        params, = solve(slope, residual)
    else:
        params, = solve(slope.row_join(quad), residual)
        if (params[0]**2-params[1]).expand() != 0:
            raise ValueError("inconsistent quadratic coordinate")
    result = (x+params[0]*d).expand()
    if field(result) != y or (j*flat(result)-flat(acc)).expand() != zeros(dim, 1):
        raise ValueError("failed forward check")
    return result


def check(n):
    # Generate observations from a stream without using the inverse solver.
    e, f, z = ladder(n)
    metric = eye(n)
    for k in range(1, n):
        metric[k, k] = metric[k-1, k-1]*k*(n-k)
    b = Matrix(n, n, lambda j, k: ((17*j+31*k+7*j*k+11)**3 % 101)-50
               + I*((3*j+5*k+1)**2 % 13))
    p = b-metric.inv()*b.H*metric
    p -= eye(n)*p.trace()/n

    def lap(x):
        return bracket(z, bracket(z, x))+bracket(e, bracket(f, x))-bracket(z, x)

    w = lap(p)
    assert w.H*metric == -metric*w
    y = bracket(p, w).expand()
    # Invert L by interpolation on the traceless spectrum.
    rem, v = y, zeros(n)
    for ell in range(1, n):
        term = rem/(ell*(ell+1))
        v += term
        rem -= lap(term)
    assert rem == zeros(n)
    acc = (bracket(v, w)+bracket(p, y)).expand()
    assert recover(y, acc) == w
    assert recover(y, -acc) == -w
    for bad_y, bad_a in ((zeros(n), zeros(n)), (y, 2*acc)):
        try:
            recover(bad_y, bad_a)
        except ValueError:
            continue
        raise AssertionError("accepted singular or inconsistent data")
    print("Exact physical round trips and rejection checks passed at N =", n, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for size in range(4, 7):
        check(size)
