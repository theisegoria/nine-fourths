# SPDX-License-Identifier: Apache-2.0
"""Independent exact rational checks for POSITIVE_STRESS. Python 3.10+."""

from fractions import Fraction as Q
from itertools import product
from math import comb, isqrt

if not __debug__:
    raise SystemExit("Run without -O")


def integral_square(p):
    # Drop common sphere area, radial three-dimensional measure r^2 dr.
    return sum(Q(a*b, i+j+3) for i, a in p.items() for j, b in p.items())


def derivative(p):
    return {i-1: i*a for i, a in p.items() if i}


def packet():
    f = {2*i: (-1)**i*comb(3, i) for i in range(4)}
    lap = {i-2: i*(i+1)*a for i, a in f.items() if i}
    d = integral_square(f)
    grad, hess, third = (integral_square(p)/d for p in
                         (derivative(f), lap, derivative(lap)))
    assert grad/3 == Q(9, 2)
    assert hess < 18**2 and hess/3 < 10**2
    assert third < 107**2
    # Conservative rationals valid for all P>=40.
    nmin = Q(".687")
    assert Q("2.13")**2 > grad/3
    assert Q(1, 2)-Q("2.13")/80 > nmin**2
    assert Q("1.415")**2 > 2
    assert Q("1.415")*grad/3 < 15*nmin**2
    assert 2*Q("2.13")+Q(28, 40)+Q(107, 1600) < Q("7.7")*nmin
    print("packet norm coefficients squared", grad, hess, third)


def constants():
    # Grid step as a multiple of sqrt(delta)/K. Use only pi>=3.
    assert Q(1, 4)**2*Q(3, 2) == Q(3, 32)
    assert 960+Q(120,3) <= 1000
    assert 1-Q(27, 960**2) > Q(".99")
    assert Q(1499, 1000)**2-1 > Q(".99")
    assert Q("7.7")/Q(".99") < Q("7.8")
    err = Q(".01")+Q(3,32)+(15+2*Q("7.8")**2)/1600
    assert 6*err*err < Q(1, 4)
    # Pair placement in units of h/3, including nearest neighbour cells.
    pairs = [q for q in product((-1,0,1), repeat=3) if q > tuple(-x for x in q)]
    assert len(pairs) == 13
    nodes = set()
    for cell, p, sign in product(product((0,1),repeat=3), pairs[:9], (-1,1)):
        node = tuple(3*x+sign*y for x, y in zip(cell,p))
        assert node not in nodes
        nodes.add(node)
    print("grid placements and joint inverse margin", err)


def analytic_variance():
    for m in range(1, 81):
        c = [comb(2*m, i) for i in range(2*m+1)]
        weight = sum(x*x for x in c)
        lag = sum(x*y for x, y in zip(c[1:],c))
        deriv = sum(x*x*(i-m)**2 for i,x in enumerate(c))
        assert weight == comb(4*m, 2*m)
        assert lag == comb(4*m, 2*m-1)
        assert Q(lag,weight) == Q(2*m,2*m+1)
        assert Q(deriv,weight) == Q(m*m,4*m-1)


def finite_shear(K, N):
    # Direct Fourier representation. W coefficients have been multiplied by
    # den*sqrt(2)*sqrt(2*lag). Before normalization the cosine envelope is c.
    m = isqrt(8*N*N)//K
    J = isqrt(isqrt(m**3))
    if J**4 < m**3:
        J += 1
    q, r = N-K*J, N
    den = q*q+r*r
    assert q > 0
    c = {-J: comb(2*m, m-J)}
    for j in range(-J,J):
        c[j+1] = c[j]*(m-j)//(m+j+1)
    lag = sum(c[j]*c[j+1] for j in range(-J,J))
    volume = sum(w*w for w in c.values())
    deriv = sum(j*j*w*w for j,w in c.items())
    assert lag > 0
    energy = 0
    stress_x = [0, 0, 0]
    prev = None
    for j, w in c.items():
        k = (K*j-q,q,r)
        v = (den*w, (den-j*K*q)*w, -j*K*r*w)
        assert max(map(abs,k)) == N > 2*K
        assert sum(a*b for a,b in zip(k,v)) == 0
        energy += 2*sum(a*a for a in v)
        # Only the adjacent positive/negative packets reach +K e_1.
        if prev is not None:
            for d in range(3):
                stress_x[d] += v[0]*prev[d]+prev[0]*v[d]
        prev = v
    scale = 4*lag*den*den
    assert 2*stress_x[1] == scale and stress_x[2] == 0
    energy = Q(energy,scale)
    assert energy == Q(volume,lag)+Q(K*K*deriv,2*den*lag)
    assert energy > 1+Q(K,6*N)
    return float((energy-1)*N/K)


def shear():
    analytic_variance()
    for N in (128, 256, 512, 1024, 2048):
        val = finite_shear(1,N)
        print("finite shear, ratio", N, "scaled excess", val)
        if N == 256:
            assert val == finite_shear(3,3*N)
    assert Q(1,3)*(1+Q(1,12)-Q(1,3)) == Q(1,4)


if __name__ == "__main__":
    packet()
    constants()
    shear()
