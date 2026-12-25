"""Exact torus checks for docs/SMALL_TORUS.md. Requires SymPy."""
from itertools import product
import sympy as s


def clean(m):
    return m.applyfunc(s.expand)


def comm(a, b):
    return a*b - b*a


def operators(n, q):
    u = s.diag(*(q**i for i in range(n)))
    v = s.Matrix(n, n, lambda i, j: int(i == (j+1) % n))
    for a, b in list(product(range(n), repeat=2))[1:]:
        m = clean(u**a * v**b)
        centred = min(a, n-a)**2 + min(b, n-b)**2
        assert centred == int(a != 0) + int(b != 0)
        lap = comm(u, comm(u.H, m)) + comm(v, comm(v.H, m))
        assert clean(lap - (6-n)*centred*m) == s.zeros(n)
    return u, v


def geometry(f, variables):
    """Check base locus, tangent ranks, and the normal kernel inverse."""
    x, y = variables[:4], variables[4:]
    jac = f.jacobian(variables)
    masks = list(product((0, 1), repeat=4))[1:]
    zeros = [i+j for i, j in product(masks, repeat=2)
             if f.subs(dict(zip(variables, i+j))) == s.zeros(8, 1)]
    assert zeros == [(1,)*8]

    a, A, b, B, c, C, d, D = variables
    chart = f.subs({a: 1, c: 1})
    coords = (A, b, B, C, d, D)
    basis = s.groebner(list(chart), *coords, order="lex")
    assert [p.as_expr() for p in basis.polys] == [
        A-D, b-D**2*d, B-D**2*d**2, C-D*d, d**3-1, D**3-1]
    minor = chart.jacobian(coords).extract([2, 3, 5, 0, 6, 7], range(6)).det()
    remainder = basis.reduce(minor)[1]
    assert basis.reduce(remainder**3)[1] in (729, -729)

    point = tuple(range(1, 9))
    sub = dict(zip(variables, point))
    j = jac.subs(sub)
    assert j[1:, 1:].det() == -21063
    z = s.Matrix([3009, 1889, 2257, 1405, 2395, 3363, 3435, 2783])
    assert j.T*z == s.zeros(8, 1)
    m = s.Matrix([f.dot(z)]).jacobian(x).T.jacobian(y)
    assert m[:3, :3].det() == -45171222016
    assert m.det() == 0
    left, = m.T.nullspace()
    right, = m.nullspace()
    image = f.subs(dict(zip(variables, list(left)+list(right))))
    expected = f.subs(sub)
    pivot = next(i for i, entry in enumerate(image) if entry)
    scalar = expected[pivot]/image[pivot]
    assert image*scalar == expected
    assert list(left/left[0]) == list(point[:4])
    assert list(right*scalar*left[0]) == list(point[4:])
    print("225 support pairs, nine simple base points, normal rank 3, inverse passed")


def check():
    u, v = operators(2, -s.S.One)
    a, b, c = s.symbols("a b c")
    assert clean(comm(s.I*(a*u+b*v), c*u*v) - 2*s.I*c*(a*v-b*u)) == s.zeros(2)
    q = (-1+s.I*s.sqrt(3))/2
    u, v = operators(3, q)
    labels = [(1, 0), (2, 0), (0, 1), (0, 2), (1, 1), (2, 2), (1, 2), (2, 1)]
    modes = [clean(q**(i*j)*u**i*v**j) for i, j in labels]
    variables = s.symbols("a A b B c C d D")
    a, A, b, B, c, C, d, D = variables
    f = s.Matrix([B*c-b*d, b*C-B*D, a*D-A*c, A*d-a*C,
                  B*d-A*D, b*D-a*d, A*C-b*c, a*c-B*C])
    for i, mode in enumerate(modes):
        assert clean(mode.H - modes[i ^ 1]) == s.zeros(3)
    for i, j in product(range(4), range(4, 8)):
        coeff = f.diff(variables[i]).diff(variables[j])
        k = next(k for k in range(8) if coeff[k])
        assert sum(abs(x) for x in coeff) == 1
        assert clean(comm(s.I*modes[i], s.I*modes[j])
                     - (q-q**2)*coeff[k]*modes[k]) == s.zeros(3)
    geometry(f, variables)
    jac = f.jacobian(variables)
    assert jac.subs(dict(zip(variables, (1, 1, 2, 2, 3, 3, 4, 4))))[1:, 1:].det() == -489
    assert (jac*s.Matrix([a, A, b, B, -c, -C, -d, -D])).applyfunc(s.expand) == s.zeros(8, 1)
    # Necessity on the nonzero chart. Capital variables are independent.
    chart = {D: A*c/a, d: a*C/A, B: a*c/C, b: A*C/c}
    assert s.cancel(f[4].subs(chart) - (a**3-A**3)*c/(a*A)) == 0
    assert s.cancel(f[0].subs(chart) - a*(c**2/C-C**2/c)) == 0
    assert all(s.cancel(f[i].subs(chart)) == 0 for i in (2, 3, 6, 7))
    h = s.symbols("h", real=True)
    for r in (1, q, q**2):
        z = s.I*h*r
        t = z*r/2
        point = [r, s.conjugate(r), -s.conjugate(r), -r,
                 -s.I*h/2, s.I*h/2, t, s.conjugate(t)]
        target = s.Matrix([z, s.conjugate(z)] + [0]*6)
        assert clean(f.subs(dict(zip(variables, point))) - target) == s.zeros(8, 1)
    print("Both symbols, 16 cross brackets, minor -489, scaling and three real lines passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
