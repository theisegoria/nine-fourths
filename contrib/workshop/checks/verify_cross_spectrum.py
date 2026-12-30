# SPDX-License-Identifier: Apache-2.0
"""Parity, projection geometry and Fourier checks for CROSS_SPECTRUM.md.

The parity and rational projection checks use exact arithmetic. The Fourier
tests evaluate the unscaled phases with floating-point coefficients. These
tests do not estimate a statistical or asymptotic lower bound.
"""
from collections import defaultdict
from cmath import exp
from fractions import Fraction as Q
from itertools import product
from math import pi, prod, sqrt

if not __debug__:
    raise SystemExit("Run without -O")


def signs():
    for p in range(4, 9):
        both = tuple(product((-1, 1), repeat=p))
        # A monomial in the p visible signs and the hidden sign reduces
        # modulo squares. Check each parity mask, including the first failure.
        for mask in range(1 << p):
            for hidden in (0, 1):
                degree = mask.bit_count() + hidden
                moment = sum(prod(x for j, x in enumerate(row) if mask >> j & 1)
                             * prod(row)**hidden for row in both)
                if hidden and degree <= p:
                    assert moment == 0
                elif hidden:
                    assert degree == p + 1 and moment == len(both)
    print("Parity masks through p=8 and the first distinguishing sign product OK")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def scale(a, v):
    return tuple(a*x for x in v)


def plus(u, v):
    return tuple(a+b for a, b in zip(u, v))


def norm2(v):
    return sum(abs(a)**2 for a in v)


def projection():
    # Permute and change signs to obtain rational unit-vector examples.
    for root in (2, 4, 8):
        D = root*root
        h = [Q((-1)**j, root) for j in range(D)]
        for B in (-1, 1):
            g = [Q(B)] + [Q(0)]*(D-1)
            assert dot(h, h) == dot(g, g) == 1
            assert root*dot(g, h) == B
            y = plus(g, scale(-Q(B, root), h))
            assert dot(h, y) == 0 and dot(y, y) == 1-Q(1, D)
        for r in (1, D//2-1, D-3):
            u = h[:r]
            t = dot(u, u)
            assert t == Q(r, D)
            # (I-uu^T)^{-1} u = u/(1-t). Check the Mahalanobis shift.
            v = scale(1/(1-t), u)
            assert plus(v, scale(-dot(u, v), u)) == tuple(u)
            assert dot(u, v)/(D-1) == t/((D-1)*(1-t))
    # A rational lower bound for the displayed asymptotic coefficient.
    a = (1-Q(1, 100))**2
    assert a / (2*(a + 2/Q("3.14"))) > Q(3, 10)
    print("Rational sign, projection and 10 percent constant checks OK")


def near(a, b):
    assert abs(a-b) < 4e-10*(1+abs(b)), (a, b)


def checkvec(u, v):
    for a, b in zip(u, v):
        near(a, b)


def cross(x, y):
    return tuple(x[(j+1)%3]*y[(j+2)%3]-x[(j+2)%3]*y[(j+1)%3]
                 for j in range(3))


def unit(v):
    return scale(1/sqrt(norm2(v)), v)


def addmode(U, k, v):
    minus = scale(-1, k)
    assert k not in U and minus not in U and any(k)
    near(dot(k, v), 0)
    U[k] = v
    U[minus] = tuple(a.conjugate() for a in v)


def cube(k):
    return max(map(abs, k))


def raw(U, K):
    """All ordered interactions retained or doing work at occupied waves."""
    out = defaultdict(lambda: (0j,)*3)
    for k, u in U.items():
        for w, v in U.items():
            if not (a := dot(w, u)):
                continue
            j = plus(k, w)
            if any(j) and (cube(j) <= K or j in U):
                out[j] = plus(out[j], scale(1j*a, v))
    return out


def example(M, p):
    K, D, eps = 100*M, M**3, (100*M)**-6
    # Use an explicit orthonormal pair with no zero entries.
    h = tuple(1/sqrt(D) for _ in range(D))
    z = tuple((-1)**j/sqrt(D) for j in range(D))
    near(dot(h, z), 0)
    B = -1
    g = plus(scale(B/sqrt(D), h), scale(sqrt(1-1/D), z))
    near(dot(g, g), 1)
    near(dot(g, h)*sqrt(D), B)
    X, L = {}, {}
    ell = 1
    while ell**3 <= K:
        w = ell**(-1/3)
        addmode(X, (0, 0, 3*ell), (w, 0, 0))
        addmode(X, (2*ell, 0, ell), (0, w, 0))
        addmode(X, (2*ell, 0, 4*ell), (0, -1j*w/4, 0))
        ell *= 2
    L.update(X)
    k0 = (K//2, 0, 0)
    addmode(L, k0, (0, eps, 0))
    s = [(-1)**(j//2) for j in range(p)]
    for j, x in enumerate(s, 1):
        addmode(L, (0, 0, 15*j), (eps*x, 0, 0))
    box = {}
    for i, k in enumerate(product(range(3*M, 4*M), range(3*M, 4*M),
                                  range(5, 5*M+1, 5))):
        u = unit(cross(k, (0, 0, 1)))
        v = unit(cross(k, u))
        box[k] = u, v
        addmode(L, k, scale(eps/sqrt(norm2(k)), plus(scale(g[i], u), scale(h[i], v))))
    assert len(box) == D
    near(2*sum(norm2(k)*norm2(L[k]) for k in box)/eps**2, 4)
    theta = (sqrt(2), pi/19, sqrt(5))
    translate = lambda U: {k: scale(exp(1j*dot(k, theta)), v) for k, v in U.items()}
    obs = translate(L)
    phase = obs[0, 0, 3][0]
    for j, x in enumerate(s, 1):
        near(obs[0, 0, 15*j][0]/eps*phase.conjugate()**(5*j), x)
    inner = 0
    for k, (u, v) in box.items():
        a, b = (dot(t, obs[k])*sqrt(norm2(k))/eps for t in (u, v))
        inner += a.real*b.real + a.imag*b.imag
    near(inner*sqrt(D), B)
    base = raw(L, K)
    checkvec(base[k0], (0, 0, 0))
    C = K/2*K**(-2/3)
    for b in (prod(s), prod(s)*B):
        U = dict(L)
        addmode(U, (0, 0, 3*K), (K**(-1/3), 0, 0))
        addmode(U, (K//2, 0, -3*K), (0, b*K**(-1/3), 0))
        R = raw(U, K)
        target = (0, 1j*b*C, 0)
        for k in R.keys() | base.keys():
            if cube(k) > K:
                continue
            diff = plus(R[k], scale(-1, base[k]))
            expected = target if k == k0 else scale(-1, target) if k == scale(-1, k0) else (0,)*3
            checkvec(diff, expected)
            near(dot(k, diff), 0)
        checkvec(scale(exp(1j*dot(k0, theta)), R[k0]), scale(obs[k0][1]/eps, target))
        for k, u in U.items():
            work = dot(tuple(a.conjugate() for a in u), R[k]).real
            value = 0
            if k in X and k[0]:
                value = .5 if 2*k[2] == k[0] else -.5
            near(work, value)
    print("Fourier signs, translated readout, pressure and every occupied work OK", M, D, p)


if __name__ == "__main__":
    signs()
    projection()
    example(4, 4)
    example(6, 5)
