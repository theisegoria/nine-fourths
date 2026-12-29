"""Exact finite algebra for docs/SPHERE_ADAPTIVE.md. Requires SymPy."""
from fractions import Fraction as F
from itertools import product

import sympy as sp

from verify_sphere_two_probes import band


def phase_residual():
    """Use coordinates z = ξ·x and azimuth θ away from the two poles."""
    z, theta, k = sp.symbols("z theta k", real=True)
    alpha = sp.Function("alpha")(z, theta)

    def lap(p):
        return sp.diff((1-z**2)*sp.diff(p, z), z) + sp.diff(p, theta, 2)/(1-z**2)

    p = alpha*sp.cos(k*z)
    expected = ((-z**2*alpha-lap(alpha)/k**2)*sp.cos(k*z)
                + (2*(1-z**2)*sp.diff(alpha, z)-2*z*alpha)*sp.sin(k*z)/k)
    assert sp.expand(-lap(p)/k**2-p-expected) == 0


def bracket(p, q):
    return p*q-q*p


def finite_spin(n):
    """Compress a localized-phase surrogate x b(z) and check the actual field.

    Use the exact coherent beta integrals of verify_sphere_two_probes.py.
    In the rational ladder basis E has unit weights and its physical
    adjoint has weights (r+1)(n-1-r). Real symbols give physical Hermitians.
    """
    z = sp.Symbol("z")

    def quant(poly, transverse=False):
        # T_{poly(z)}, or T_{x poly(z)} from u=x+i y and its adjoint.
        m = int(transverse)
        result = sp.zeros(n)
        for (deg,), c in sp.Poly(poly, z).terms():
            for r, value in enumerate(band(n, m, deg)):
                if transverse:
                    result[r+1, r] += c*value/2
                    result[r, r+1] += c*value*(r+1)*(n-1-r)/2
                else:
                    result[r, r] += c*value
        return result

    e, adj = sp.zeros(n), sp.zeros(n)
    for r in range(n-1):
        e[r+1, r], adj[r, r+1] = 1, (r+1)*(n-1-r)
    axis = sp.diag(*(i-sp.Rational(n-1, 2) for i in range(n)))

    def casimir(p):
        result = bracket(axis, bracket(axis, p))
        for u, v in [(e, adj), (adj, e)]:
            result += bracket(u, bracket(v, p))/2
        return result

    k = 3
    b = 1-(k*z)**2/2+(k*z)**4/24
    d = k*z-(k*z)**3/6
    B, D, X = quant(b), quant(d), quant(1, True)
    assert bracket(B, D).is_zero_matrix
    assert not bracket(X, D).is_zero_matrix
    P = quant(b, True)
    assert P != X*B
    # -Δ(x b(z)) = x (2 b + 4 z b' - (1-z²)b'').
    f = (2*b+4*z*b.diff(z)-(1-z**2)*b.diff(z, 2))/k**2
    W = casimir(P)
    assert W == k**2*quant(f, True)
    assert bracket(P, W) == k**2*bracket(P, quant(f-b, True))
    assert not bracket(P, W).is_zero_matrix

    # P,H are Hermitian streams. The physical streams are iP, iH.
    H = quant(z**2-sp.Rational(1, 3))
    assert H.trace() == P.trace() == 0
    delta = sp.Rational(7, 3)

    def field(stream):
        return bracket(sp.I*stream, sp.I*casimir(stream))

    for stream in (sp.zeros(n), H, H+P):
        mid = field(stream)+delta**2*field(P)
        response = -(bracket(stream, W)+bracket(P, casimir(stream)))
        for sign in (-1, 1):
            assert field(stream+sign*delta*P) == mid+sign*delta*response


def selectors():
    """Test active directions including zero, parallel and equal-length rows."""
    for x, y, u, v in product(range(-2, 3), repeat=4):
        rows = [x*x+y*y, u*u+v*v]
        g2, det2 = sum(rows), (x*v-y*u)**2
        # b = 3/2. Fallback is the first coordinate direction.
        active = g2 < F(9, 4)
        if active:
            assert max(y*y, v*v) < F(9, 4)
        for r2 in rows:
            if 9*r2 <= g2:
                continue
            active = True
            # det²/r² ≤ 9 s_min², with 2 s_min² = g²−√(g⁴−4 det²).
            bound = g2-F(2*det2, 9*r2)
            assert bound >= 0 and bound**2 >= g2**2-4*det2 >= 0
        assert active


def exponents():
    """Exponents of N, with positive w and b here denoting decay rates."""
    target, w = F(55, 46), F(7, 23)
    for count, k, b in [(F(6, 23), F(10, 23), F(3, 23)),
                        (2*w, F(8, 23), F(1, 23))]:
        a = w-count/2
        assert w < k < F(1, 2) and k <= 2*w
        assert 2*k-a == F(16, 23)
        assert k-b == w and a+k <= 2*w
        assert min(F(3, 2)-max(w, a), 2-2*w, F(1, 2)+2*k-a) == target
        q = F(3, 2)+2*k-2*w-a
        assert q == F(73, 46)
        assert 2*target-q == F(37, 46)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    phase_residual()
    for size in range(4, 11):
        finite_spin(size)
    selectors()
    exponents()
    print("Exact phase residual, spin fields at N=4..10, 625 row pairs and powers passed")
