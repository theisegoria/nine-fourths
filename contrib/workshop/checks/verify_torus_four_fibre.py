"""Exact N=4 torus rank and fibre certificates. Python 3 and SymPy."""
from sympy import I, Matrix, diag, eye, zeros, trace
U = diag(1, I, -1, -I)
V = Matrix(4, 4, lambda i, j: int((i-j) % 4 == 1))
J = U**2 * V**2
P = (I-1)*V + (1+I)*V**3 + (U+U**3)*V**2 + 2*I*U**2 + I*U**2*(V**3-V)
P = P.expand()


def comm(x, y):
    return x*y - y*x


def lap(x):
    return (comm(U, comm(U.H, x)) + comm(V, comm(V.H, x))).expand()


def field(x):
    return comm(x, lap(x)).expand()


def coords(x):
    assert x.H == -x and trace(x) == 0
    return Matrix([x[i, i].as_real_imag()[1] for i in range(3)] +
                  [z for i in range(4) for j in range(i+1, 4)
                   for z in x[i, j].as_real_imag()])


def basis():
    for i in range(3):
        yield I*(eye(4)[:, i]*eye(4)[i, :]-eye(4)[:, 3]*eye(4)[3, :])
    for i in range(4):
        for j in range(i+1, 4):
            e = zeros(4)
            e[i, j] = 1
            yield e-e.T
            yield I*(e+e.T)


def derivative(p, h):
    return (comm(h, lap(p)) + comm(p, lap(h))).expand()


def matrix(p):
    return Matrix.hstack(*(coords(derivative(p, h)) for h in basis()))


def stencil(x):
    # Independent entrywise Laplacian from note.tex, eq. laps torus.
    sigma = (2, 4, 6, 4)
    return Matrix(4, 4, lambda i, j: sigma[(j-i) % 4]*x[i, j]
                  - x[(i+1) % 4, (j+1) % 4] - x[(i-1) % 4, (j-1) % 4])


def direct(x):
    return comm(x, stencil(x)).expand()


def unrestricted(u, w, shell, rows):
    """Certify the full-target approximation path in the original stencil."""
    from sympy import symbols
    t = symbols("t", positive=True)  # reciprocal of s
    z0 = Matrix([0, -1, -1, 1, -1, 1, 0])/4
    z1 = Matrix([-1, 0, -2, 1, 0, 0, 0])/4
    z2 = Matrix([-2, 4, 0, 0, 4, 0, -1])/16
    coeff = z0/t+t*z1+t**3*z2
    even = sum((a*m for a, m in zip(coeff, shell+[I*J])), zeros(4))
    extra = U*V**2-(U*V**2).H
    stream = t*u+w/t+t**3*extra+even
    out = direct(stream)
    change = 4*comm(u, extra).expand()
    assert change != zeros(4)
    assert ((out+J*out*J-direct(P)-J*direct(P)*J)/2-t**4*change).expand() == zeros(4)
    odd = coords(((out-J*out*J)/2).expand())[rows, :]
    for entry in odd-eye(8)[:, 1]:
        assert (entry-entry.coeff(t, 4)*t**4-entry.coeff(t, 6)*t**6).expand() == 0


def odd_slice(index, system, v, u, w, shell):
    """Check the full odd slice and a real path to a missed target."""
    from sympy import symbols
    rows = [0, 1, 3, 4, 5, 7, 8, 11]
    projected = [coords(((m-J*m*J)/2).expand()) for m in basis()]
    assert Matrix.hstack(*projected)[rows, :].rank() == 8
    tests = [
        Matrix([[1, 0, -1, -2, 0, 1, -2, 2], [0, -1, -1, 0, 0, -1, 0, 0],
                [0, 0, -1, -1, 0, -1, 1, 0], [1, 0, 0, 0, 0, 0, 0, 1]]),
        Matrix([[0, 0, 3, 3, 0, -3, 3, 0], [0, -1, 3, 3, -1, -3, 3, 0],
                [0, 2, 2, -1, -1, 2, 1, 0], [0, 2, 2, -2, -1, 2, 0, 1]]),
    ]
    left = tests[index]
    block = system[rows, :]
    assert left.rank() == 4
    assert ((left[:2, :]+v*left[2:, :])*block).expand() == zeros(2, 7)
    selected = [[0, 1, 3, 4, 6, 7], [0, 1, 2, 3, 5, 6]][index]
    minor = block[selected, [0, 1, 2, 3, 4, 6]].det(method="domain-ge")
    assert minor.expand() == [2048*v**2, 1024*v**4][index]
    assert left[:, 1] == Matrix([0, -1, 2*index, 2*index])
    if index == 0:
        unrestricted(u, w, shell, rows)
        s = symbols("s", positive=True)
        coeff = Matrix([2, 4*(3*v-2), 8*v, 2*(2*v**2+2*v-1),
                        4*(v+2), 0, -1])/(16*v**2)
        even = sum((a*m for a, m in zip(coeff, shell+[I*J])), zeros(4))
        stream = u/s+s*w+s*even.subs(v, s**2)
        out = direct(stream)
        assert (out+J*out*J-direct(P)-J*direct(P)*J).expand() == zeros(4)
        odd = coords(((out-J*out*J)/2).expand())[rows, :]
        assert odd == eye(8)[:, 1]+Matrix([1, 1, -1, 1, 0, 0, 0, 0])/s**2


def ray():
    """Eliminate all other preimages of the displayed target."""
    from sympy import symbols
    variables = symbols("a b c d e f g h", real=True)
    a, b, c, d, e, f, g, h = variables
    v = symbols("v", real=True)

    def pair(w, m):
        return (w*m-(w*m).H).expand()

    x = pair(a+I*b, U)+pair(c+I*d, V)
    y = pair(e+I*f, U*V**2)+pair(g+I*h, U**2*V)
    assert lap(x) == 2*x and lap(y) == 6*y
    target = direct(P)
    even = ((target+J*target*J)/8).expand()
    odd = coords(((target-J*target*J)/2).expand())
    residual = coords(comm(x, y).expand()-even)
    equations = Matrix([c*h-d*g-1, a*h-c*f, a*g-d*f, a*f-d*g,
                        b*e-d*g, b*h-c*e-1, b*g-d*e+1])
    # Each linear expression is a combination of the seven residuals.
    multipliers = Matrix([
        [a*b*g+a*b*h-a*d*e-b*c*f, -b*c*h+b+c*d*e, b*c*g-c**2*e,
         -a*b*g-a*b*h+a*c*e+a*d*e, 0, a*a*f-a*c*g, a*a*f-a*c*g+a],
        [-a*a*g+b*b*g, -a*b*e+a*c*g, -a*b*e+a*d*h-a,
         -b*b*g-b*b*h+c*c*g+d*d*h-d, a*a*g+a*a*h-c*c*g-d*d*h+d,
         a*b*f-b*c*g+d, a*b*f-b*d*h+b-c],
        [-a*e*g+b*f*g, -b*g*g+c*e*g, b*g*h-d*e*g-e, 0,
         -b*f*g-b*f*h+c*e*f+d*e*f, b*e*f-c*f*g, b*e*f-c*f*g+f],
        [-d*e*e+d*f*f, -b*e*f+d*f*h, -b*e*f+c*f*g-f,
         b*e*g+b*e*h-c*g*g-d*h*h+g,
         -b*e*g-b*e*h+c*e*e-c*f*f+c*g*g+d*e*e-d*f*f+d*h*h-g,
         b*e*e-d*e*h-g, b*e*e-c*e*g+e+h],
    ])
    assert (multipliers*equations).expand() == Matrix([a, b-c-d, f, e+g+h])
    # Compare equation spans including constants, without solving numerically.
    terms = [p*q for p in variables[:4] for q in variables[4:]]+[1]

    def coefficients(polys):
        return Matrix([[z.coeff(t) for t in terms[:-1]] +
                       [z.subs(dict.fromkeys(variables, 0))] for z in polys])

    left, right = coefficients(residual), coefficients(equations)
    assert left.rank() == right.rank() == left.col_join(right).rank() == 7

    projected = [((m+J*m*J)/2-trace(J*m)*J/4).expand() for m in basis()]
    shell = [projected[j] for j in (0, 3, 4, 6, 7, 8)]
    assert Matrix.hstack(*(coords(m) for m in shell)).rank() == 6
    assert all(lap(m) == 4*m for m in shell)
    cases = [
        ((0, 1, 1, 0, 0, 0, -1, 1), [0, 1, 3, 4, 5, 8, 11], -16384*v**3),
        ((0, 0, 1, -1, -1, 0, 0, 1), [0, 1, 3, 4, 5, 7, 8], -49152*v**3*(v-1)),
    ]
    for index, (values, rows, expected) in enumerate(cases):
        sub = dict(zip(variables, values))
        jac = equations.jacobian([a, b, d, e, f, g, h])
        assert jac.subs(sub).det() == (1, -1)[index]
        assert residual.subs(sub) == zeros(15, 1)
        u, w = x.subs(sub), y.subs(sub)
        cols = [coords(comm(m, -2*u+2*v*w).expand()) for m in shell]
        cols.append(coords(comm(I*J, -6*u-2*v*w).expand()))
        system = Matrix.hstack(*cols)
        odd_slice(index, system, v, u, w, shell)
        minor = system.row_join(odd)[rows, [0, 1, 2, 3, 4, 6, 7]]
        assert (minor.det(method="domain-ge")-expected).expand() == 0
        if expected.subs(v, 1) == 0:
            assert (u+w+(P-J*P*J)/2).expand() == zeros(4)
            assert system.subs(v, 1).rank() == 6
    assert direct(I*P) == -target
    print("Both normalized Jacobians and unrestricted fourth-order path passed")
    print("Odd slice: both rank certificates and symbolic limit path passed")
    print("Explicit ray: even equations, both augmented minors and surviving line passed")


def main():
    assert J.H == J and J**2 == eye(4)
    assert Matrix.hstack(*(coords(h) for h in basis())) == eye(15)
    coords(P)
    for a in range(4):
        for b in range(4):
            e = U**a * V**b
            assert J*e*J == (-1)**(a+b)*e
            assert lap(e) == stencil(e)
            if (a+b) % 2 == 0 and (a, b) not in ((0, 0), (2, 2)):
                assert lap(e) == 4*e
    for h in basis():
        assert (direct(P+h)-direct(P-h)).expand() == 2*derivative(P, h)
    linear = Matrix.hstack(*(coords(lap(h)) for h in basis()))
    jac = matrix(P)
    minor = jac[:14, :14].det(method="bareiss")
    assert minor == 3298534883328
    assert jac.rank() == (jac * linear.inv()).rank() == 14
    print("Stream minor:", minor, "  Stream and vorticity ranks: 14")

    d = lap(P)-4*P
    r = ((d-J*d*J)/2).expand()
    h = (I*(r**2-trace(r**2)*eye(4)/4)).expand()
    assert h != zeros(4) and jac*coords(h) == zeros(15, 1)
    assert lap(h) == 4*h and comm(h, d).expand() == zeros(4)
    assert field(P+h) == field(P) == field(P-h)
    print("Nonzero fibre direction:", list(coords(h)))

    # Normal to the differential image, in the real coordinate dual.
    z = Matrix([3, 4, 3, 0, 2, 4, 0, 0, 2, 0, 2, -4, -2, 0, 2])
    assert jac.T*z == zeros(15, 1)
    polar = Matrix.vstack(*(z.T*matrix(v) for v in basis()))
    assert polar == polar.T
    kernel = Matrix.hstack(coords(P), coords(h))
    assert kernel.rank() == 2 and polar*kernel == zeros(15, 2)
    minor = polar[:13, :13].det(method="bareiss")
    assert minor == -59373627899904
    assert polar.rank() == 13
    # Independently verify every coefficient of the binary restriction.
    from sympy import symbols
    a, b = symbols("a b", real=True)
    assert direct(P) != zeros(4)
    assert (direct(a*P+b*h)-a**2*direct(P)).expand() == zeros(4)
    print("Normal polar minor:", minor, "  Rank: 13, binary restriction passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable certificate checks")
    main()
    ray()
