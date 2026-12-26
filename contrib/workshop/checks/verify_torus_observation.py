"""Exact checks for TORUS_OBSERVATION.md, run from the Workshop root."""
from sympy import I, Matrix, Rational, diag, eye, zeros

from verify_torus_multiplicity import TARGET, coords, field, matrices, norm


def reconstruction():
    basis = eye(15).columnspace()
    k = Matrix.hstack(*(coords(matrices(v)[1]) for v in basis))
    solve = k.inv()
    values = [field(v) for v in basis]

    def derivative(x):
        fx = field(x)
        return Matrix.hstack(*(field(x+v)-fx-y for v, y in zip(basis, values)))

    slices = [derivative(v) for v in basis]
    bound = max(sum(abs(c) for m in slices for c in m[i, :]) for i in range(15))
    assert bound == 160 and norm(solve) == Rational(7, 8)
    m = derivative(solve*TARGET)
    assert m.det() == Rational(-41542551203970449593035915264, 1953125)
    inv = m.inv()
    assert inv*m == eye(15) and norm(inv) < 4
    assert 4*bound*norm(solve)*Rational(1, 1120) <= Rational(1, 2)
    x = Matrix([1, -2, 1, 2, 1, -2, 1, 0, -2, 0, -1, 2, -1, 0, 1])
    assert field(x) == TARGET
    # Acceleration from direct commutators, independent of the Jacobian assembly.
    h, z = matrices(x)
    dh, dz = matrices(solve*TARGET)
    assert coords(dz) == TARGET
    acceleration = coords((-I*(dz*h+z*dh-dh*z-h*dz)).expand())
    assert inv*acceleration == x
    assert inv*(-acceleration) == -x
    # A nonsingular linear solve alone cannot validate observations.
    assert field(inv*zeros(15, 1)) != TARGET
    print("Exact reconstruction, inconsistent pair and uniform bound passed")


def collision():
    # N = 4, d = 2. The central shift U^2 commutes with both generators.
    u = diag(1, I, -1, -I)
    v = eye(4)[:, [1, 2, 3, 0]]
    j = u**2
    assert j.trace() == 0 and j != zeros(4)
    assert j*v**2 == v**2*j
    x = u+u.H+v**2
    for centred in (False, True):
        def lap(h):
            if centred:
                return 3*h-sum((g*h*g.H+g.H*h*g-g**2*h*(g.H)**2/2
                                for g in (u, v)), zeros(4))
            return 4*h-sum((g*h*g.H+g.H*h*g for g in (u, v)), zeros(4))

        def velocity(h):
            return (lap(h)*h-h*lap(h)).expand()

        assert lap(j) == 4*j
        assert velocity(x) != zeros(4)
        for t in (-2, 1, 3):
            assert velocity(x+t*j) == velocity(x)
    print("Nonstationary central shifts passed for both symbols")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    reconstruction()
    collision()
