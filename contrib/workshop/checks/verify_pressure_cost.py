# SPDX-License-Identifier: Apache-2.0
"""Finite sign allocation and the extra gate in PRESSURE_CURVATURE.md.

Use a rational circle in place of roots for the interpolation test.
The lower bound for the actual markers uses their Fourier supports.
"""
from fractions import Fraction as Q
from itertools import product


if not __debug__:
    raise SystemExit("Run without -O")


def sign_algebra():
    """Recover all four coefficients directly on the four sign pairs."""
    basis = ((1,1), (1,-1), (-1,1), (-1,-1))
    for f, g in product(product((-1,0,1), repeat=4), repeat=2):
        def value(c, a, b):
            return c[0]+a*c[1]+b*c[2]+a*b*c[3]
        mixed = sum(a*b*value(f,a,b)*value(g,a,b) for a,b in basis)
        assert mixed == 4*sum(x*y for x,y in zip(f, reversed(g)))


def support(m):
    """Close the admissible sign supports under multiplication and addition."""
    plus = lambda x, y: tuple((a+b)%m for a,b in zip(x,y))
    A = {(x%m,0,0) for x in (-1,1)}
    B = {(0,x%m,0) for x in (-1,1)}
    C = {(0,0,x%m) for x in (-1,0,1)}
    mixed = set()
    while True:
        nxt = mixed | {plus(a,b) for a,b in product(A,B)}
        nxt |= {plus(c,t) for c,t in product(C,mixed)}
        if nxt == mixed:
            break
        mixed = nxt
    assert len(mixed) == 4*m < m**3
    assert (0,0,0) not in mixed
    print("sign restriction",m, "accessible",len(mixed),"required",m**3)


def interpolation(m):
    """Exact arithmetic with a general separating projection on a finite set."""
    points = [Q(m*m-j*j, m*m+j*j) for j in range(m)]
    assert len(set(x*x for x in points))==m and all(points)
    t, u = m**3, m**10
    values = {}
    for i, j, k in product(range(m), repeat=3):
        a, b, c = points[i],points[j],points[k]
        h = a*a+t*t*b*b+u*c
        assert h not in values
        values[h] = (i,j,k)
        for x,y in product((-1,1),repeat=2):
            p = (x*a)*(y*b)
            q = (x*a+t*y*b)**2
            assert p == x*y*a*b and q-2*t*p+u*c == h
    # Distinct h and nonzero p give a nonzero Vandermonde determinant.
    # Interpolate a signed test array via divided differences for m=3.
    if m == 3:
        H = list(values)
        w = [Q(2*i-j+5*k+1)/(points[i]*points[j]) for i,j,k in values.values()]
        for d in range(1,len(w)):
            for j in range(len(w)-1,d-1,-1):
                w[j] = (w[j]-w[j-1])/(H[j]-H[j-d])
        for h,(i,j,k) in values.items():
            for x,y in product((-1,1), repeat=2):
                p = x*y*points[i]*points[j]
                # Horner with signed seed p. It takes D-1 products.
                out = p*w[-1]
                for j0 in range(len(w)-2,-1,-1):
                    out = out*(h-H[j0])+p*w[j0]
                assert out == x*y*(2*i-j+5*k+1)
    print("separating seed",m,len(values),"sites",len(values)+1,"products")


if __name__ == "__main__":
    sign_algebra()
    for m in (3,5,7,9,13):
        support(m)
        interpolation(m)
