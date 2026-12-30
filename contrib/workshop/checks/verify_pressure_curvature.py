# SPDX-License-Identifier: Apache-2.0
"""Independent checks of PRESSURE_CURVATURE.md on Fourier coefficients."""

from cmath import exp, pi
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import sqrt


if not __debug__:
    raise SystemExit("Run without -O")


A, B, C = (-1, 2, -2), (-2, 1, 2), (2, 2, 1)
E1, E2, E3 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
O = (0, 0, 0)
M0 = (0, 0, 0, 0, 0, 0)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def scale(c, a):
    return tuple(c*x for x in a)


def norm(a):
    return sqrt(sum(abs(x)**2 for x in a))


def inner(a, b):
    return sum(x.conjugate()*y for x, y in zip(a, b))


def asserted_close(a, b, eps=1e-8):
    assert abs(a-b) <= eps*(1+max(abs(a), abs(b))), (a, b)


def build(m):
    K = 448*m
    R = m**(-1/3)
    low, high, tags = {}, {}, {}

    def half(table, k, v, tag):
        assert k not in tags and scale(-1, k) not in tags
        assert abs(dot(k, v)) <= 1e-10*(1+norm(k)*norm(v))
        table[k] = v
        table[scale(-1, k)] = tuple(x.conjugate() for x in v)
        tags[k] = tag
        tags[scale(-1, k)] = scale(-1, tag)

    l = 1
    while l <= m:
        w = (3*l)**(-1/3)
        half(low, scale(3*l, A), scale(w/3, B), M0)
        half(low, scale(l, add(A, scale(2, B))), scale(w/3, C), M0)
        half(low, scale(l, add(scale(4, A), scale(2, B))), scale(-1j*w/12, C), M0)
        l *= 2
    for j, d in enumerate((1, 4, 19)):
        half(low, scale(d, add(A, B)), scale(1/48, C),
             tuple(int(i == j) for i in range(6)))
    for t in range(m):
        ell = 7*(20*m+t)
        for d in range(2*m-1):
            y = 7*(40*m+d)
            weight = R*min(d+1, 2*m-1-d)*280*m/(m*m*y)
            for k, sign in [((0, y, 3*K+ell), 1), ((0, 3*K+ell, y), -1)]:
                half(high, k, scale(sign*weight, E1), O+k)
        for i in range(m):
            x = 7*(40*m+2*i+1)
            for k, v in [((x, 0, -3*K+ell), E2), ((x, -3*K+ell, 0), E3)]:
                half(high, k, scale(R/m, v), O+k)
    assert all(max(map(abs, k)) <= K for k in low)
    assert all(2*K < max(map(abs, k)) < 4*K for k in high)
    return low, high, tags


def phase(label, m, site, eps, eta):
    i, j, l, x, y, z = label
    X = x//7
    Y = y//7
    Z = z//7
    return (eps**(i+X)*eta**(j+X)
            * exp(2j*pi*(dot(site, (i+X, j+Y, l+Z)) % m)/m))


def quartets(m):
    low, high, tags = build(m)
    # Polynomial labels are additive in a convolution. Every two
    # decompositions of the same coefficient must have identical tag.
    cache = {O: M0, **tags}
    for k, l in combinations_with_replacement(tags, 2):
        p = add(k, l)
        marker = add(tags[k], tags[l])
        assert cache.setdefault(p, marker) == marker, (m, k, l, p)
    if m >= 7:
        k1 = (7*(40*m+7), -3*448*m+7*(20*m), 0)
        k2 = (7*(40*m+1), -3*448*m+7*(20*m+6), 0)
        assert k1 in high and k2 in high
        assert add(sub(k1, k2), scale(14, add(A, B))) == O
        assert abs(phase(sub(tags[k1], tags[k2]), m, (1, 0, 0), 1, 1)-1) > 0.1
    print(f"m={m}: {len(tags)} occupied, {len(cache)} distinct pair/single sums passed")


def convection(U):
    raw = {}
    for p, u in U.items():
        for q, v in U.items():
            k = add(p, q)
            term = scale(1j*dot(q, u), v)
            raw[k] = add(raw.get(k, O), term)
    N, pressure = {}, {}
    for k, val in raw.items():
        if k == O:
            continue
        proj = dot(k, val)/dot(k, k)
        pressure[k] = 1j*proj
        N[k] = sub(val, scale(proj, k))
    return N, pressure


def jet(U, nu):
    N, pressure = convection(U)
    dU = {k: sub(scale(-1, N.get(k, O)), scale(nu*dot(k, k), U.get(k, O)))
          for k in N.keys() | U.keys()}
    # Compute second velocity derivative only where U is nonzero.
    E2 = {k: norm(v)**2 for k, v in dU.items()}
    for k, v in U.items():
        w = O
        for p, u in U.items():
            q = sub(k, p)
            z = dU.get(q, O)
            w = add(w, add(scale(1j*dot(q, u), z), scale(1j*dot(p, z), u)))
        # No Leray needed against v, which is transverse.
        E2[k] -= inner(v, add(w, scale(nu*dot(k, k), dU[k]))).real
    return N, pressure, dU, E2


def finite_dynamics():
    m = 3
    low, high, tags = build(m)
    nu = 1/sum(dot(k, k)*norm(v)**2 for k, v in (low | high).items())
    X = {k: v for k, v in low.items() if tags[k] == M0}
    nX, _ = convection(X)
    for r in (7, 13, 14, 25, 26):
        work = sum(inner(v, nX.get(k, O)).real for k, v in X.items() if dot(k, k) <= r*r)
        asserted_close(work, 1)
    E = low | high
    base = jet(E, nu)
    H = m**(-1/3)
    for site, eps, eta in (((1, 2, 2), -1, 1), ((0, 1, 2), 1, 1), ((2, 1, 2), -1, -1)):
        l = {k: scale(phase(tags[k], m, site, eps, eta), v) for k, v in low.items()}
        h = {k: scale(phase(tags[k], m, site, eps, eta), v) for k, v in high.items()}
        N0, _ = convection(l)
        for hard in (False, True):
            U = l | (h if hard else high)
            N, p, dU, E2 = jet(U, nu)
            for k in dU:
                if k in U:
                    asserted_close(inner(U[k], N.get(k, O)), inner(X.get(k, O), nX.get(k, O)))
                jetk = (*U.get(k, O), *dU[k], p.get(k, 0))
                refk = (*E.get(k, O), *base[2][k], base[1].get(k, 0))
                for i, x in enumerate(jetk):
                    for j, y in enumerate(jetk):
                        asserted_close(x*y.conjugate(), refk[i]*refk[j].conjugate())
                if max(map(abs, k)) <= 448*m:
                    asserted_close(p.get(k, 0), 0)
                for u, v in zip(dU[k], base[2][k]):
                    asserted_close(abs(u), abs(v))
                asserted_close(abs(p.get(k, 0)), abs(base[1].get(k, 0)))
                asserted_close(E2[k], base[3][k], 1e-6)
            T = {k: sub(v, N0.get(k, O)) for k, v in N.items()
                 if max(map(abs, k)) <= 448*m and norm(sub(v, N0.get(k, O))) > 1e-8}
            assert len(T) == 2*m*(2*m-1)**2
            for k, v in T.items():
                x, y, z = k
                if x < 0:
                    continue
                d, e = y//7-40*m, z//7-40*m
                w = (1j*H**2/m**3*min(d+1, 2*m-1-d)*min(e+1, 2*m-1-e)*280*m*x)
                if hard:
                    w *= phase(O+k, m, site, eps, eta)
                asserted_close(norm(sub(v, (0, w/y, -w/z))), 0)
    print("Direct unforced convolution, pressure, transfer and second derivatives passed")


def weights():
    for m in (3, 5, 7, 9, 17, 37):
        bins = [0]*m
        for d in range(2*m-1):
            bins[d % m] += min(d+1, 2*m-1-d)**2
        assert 2*min(bins) >= m*m and max(bins) == m*m
        assert 3*sum(bins) == 2*m**3+m
        assert len({(2*i+1) % m for i in range(m)}) == m
    assert 4*F(42, 40)**4*F(19, 27)**2 < F("2.41")
    assert F("2.41")+(F(150*42, 280*40))**2 < 3
    # Outward rational estimates for cube roots.
    assert 3*F(7, 10)**3 > 1 and 2*F(4, 5)**3 > 1
    assert 3**4 < F(13, 3)**3 and 2**4*F(2, 5)**3 > 1
    assert F(61, 2)*F(13, 3)/F(3, 5)+F(36*(1+16+361), 256) < 17**2
    print("Covariance weights and uniform full-output constants passed")


if __name__ == "__main__":
    weights()
    for m in (3, 5, 7, 9):
        quartets(m)
    finite_dynamics()
