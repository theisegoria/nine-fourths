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
