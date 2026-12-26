"""Exact checks for TORUS_DIAGONAL.md. Python 3 and SymPy."""
from sympy import I, Matrix, diag, eye, expand, sqrt


def shell_test(n, b, centred):
    # Test the multiplier difference as a Laurent polynomial modulo Phi_n.
    from sympy import Poly, cyclotomic_poly, symbols
    x = symbols("x")
    phi = Poly(cyclotomic_poly(n, x), x)

    def weight(k):
        k %= n
        return min(k, n-k)**2 if centred else 2-x**k-x**((-k) % n)

    r = 2 if b in (1, n-1) else 1
    return r*b % n != 0 and all(
        not Poly(weight(a)+weight(b)-weight(r), x).rem(phi).is_zero
        for a in range(n))


def direct(n, q, centred):
    # Compare the derivative at a real diagonal to a solve in matrix entries.
    u = diag(*[expand(q**j) for j in range(n)])
    v = eye(n)[:, list(range(1, n))+[0]]
    assert (u*v-q*v*u).expand().is_zero_matrix

    def lap(x):
        if not centred:
            return (4*x-u*x*u.H-u.H*x*u-v*x*v.H-v.H*x*v).expand()
        # N=4. The circulant with symbol (0,1,4,1) has first
        # row (3/2,-1,1/2,-1).
        assert n == 4
        return (3*x-sum((g*x*g.H+g.H*x*g-g**2*x*(g.H)**2/2 for g in (u, v)),
                        Matrix.zeros(n))).expand()

    def bracket(x, y):
        return x*y-y*x

    def field(x):
        return -bracket(x, lap(x)).expand()

    d = diag(*[2**j for j in range(n)])
    d -= d.trace()*eye(n)/n
    assert field(d).is_zero_matrix
    def jac(h):
        return -(bracket(d, lap(h))+bracket(h, lap(d))).expand()

    if n == 6:
        # Imaginary and real entries on consecutive links give a
        # nonzero diagonal at second order.
        z = Matrix.zeros(n)
        z[0, 1], z[1, 0] = I, -I
        z[1, 2] = z[2, 1] = 1
        assert field(z)[0, 0] == 2*I
        assert jac(z).diagonal().is_zero_matrix
        for r in (2, 7):
            assert (field(r*d+z/r)-jac(z)-field(z)/r**2).expand().is_zero_matrix

    pairs = [(i, j) for i in range(n) for j in range(i)]
    basis = [eye(n)[:, i]*eye(n)[j, :]+eye(n)[:, j]*eye(n)[i, :] for i, j in pairs]

    images = [jac(h) for h in basis]
    assert all((y+y.T).is_zero_matrix and all(c.is_real for c in y) for y in images)
    m = Matrix([[y[i, j] for y in images] for i, j in pairs])
    if n == 3 or (n == 4 and not centred):
        assert m.det() == 0
        return
    target = Matrix([i+2*j+1 for i, j in pairs])
    coeff = m.inv()*target
    h = sum((c*z for c, z in zip(coeff, basis)), Matrix.zeros(n))
    t = jac(h)
    assert Matrix([t[i, j] for i, j in pairs]) == target
    for r in (2, 7):
        assert (field(r*d+h/r)-t-field(h)/r**2).expand().is_zero_matrix


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for n in range(3, 25):
        for centred in (False, True):
            for b in range(1, n):
                assert shell_test(n, b, centred) == (b not in (1, n-1) or n >= 5
                                                     or (n == 4 and centred))
    direct(3, (-1+I*sqrt(3))/2, False)
    direct(4, I, False)
    direct(4, I, True)
    direct(6, (1+I*sqrt(3))/2, False)
    print("Both symbols through 24 and four matrix-entry checks passed")
