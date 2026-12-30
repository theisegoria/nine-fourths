# SPDX-License-Identifier: Apache-2.0
"""Exact signed-pair and closed-list checks for FINITE_ORDER.md."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt


def plus(k, l):
    return (k[0]+l[0], k[1]+l[1], k[2]+l[2])


def minus(k):
    return tuple(-x for x in k)


def dot(k, l):
    return sum(x*y for x,y in zip(k,l))


def size(k):
    return max(map(abs, k))


def check(d, m):
    assert m % 2 and m >= 5 and d >= 4
    b = d+1+d%2
    a = isqrt(b-1)+1
    a += 1-a%2
    qx, q = b*b*a, b*b*(a+2)
    assert qx % 2 and q % 2 and gcd(a,a+2) == 1
    r = range(-d,d+1)
    # Check a superset of possible signed counts. For fixed diagonal
    # marker count, the two remaining residue equations are independent.
    for u in r:
        left = [(i,j) for i,j in product(r,repeat=2)
                if (i+j*b+u*b*b) % qx == 0]
        right = [(i,j) for i,j in product(r,repeat=2)
                 if (i+j*b+u*b*b) % q == 0]
        if left and right:
            assert u == 0 and left == right == [(0,0)]

    K, B, xs = 64*q*m, 87*q*m, 40*q*m
    h = qx*next(i for i in range(1,m+1) if i**3 >= m*m)+1
    t = q*m+1
    assert b*b < h < t < 2*q*m
    waves = {}

    def put(k, tag, axis, coeff=1):
        assert k[axis] == 0 and k not in waves and minus(k) not in waves
        for l in (k, minus(k)):
            waves[l] = (tag, axis, F(coeff))

    put((0,0,t),"X",0)
    put((h,0,0),"X",1)
    put((h,0,t),"X",1)
    for k in ((b,0,0), (0,0,b), (b*b,0,b*b)):
        put(k,"M",1)
    x = [qx*(40*m+2*i+1) for i in range(m)]
    y = [q*(40*m+p) for p in range(2*m-1)]
    c = [min(p+1,2*m-1-p) for p in range(2*m-1)]
    for u in range(m):
        l = q*(20*m+u)
        for z,v in zip(y,c):
            put((0,-z,B-l),"A",0,F(v*xs,m*z))
            put((0,B-l,-z),"C",0,-F(v*xs,m*z))
        for w in x:
            put((w,0,-B-l),"B",1)
            put((w,-B-l,0),"D",2)
    raw = defaultdict(lambda:[F(0)]*3)
    work = Counter()
    for k,(p,i,alpha) in waves.items():
        if p in "ABCD":
            assert K+2*q*m < size(k) < K+44*q*m
            assert k[0] % qx == k[2] % q == 0
            assert k[0] % 2 == (p in "BD")
        for l,(r0,j,beta) in waves.items():
            z = plus(k,l)
            if z in waves:
                assert p == r0 == waves[z][0] == "X"
                if l[i]:
                    # The high coefficient has phase -i for positive
                    # first component. Read the two powers of sqrt(h)
                    # and the phase sign separately.
                    assert abs(l[0]) == abs(z[0]) == h and i == 0 and j == 1
                    assert (abs(l[2]),abs(z[2])) in ((t,0),(0,t))
                    phase_l = (1 if l[0] < 0 else -1) if l[2] else 0
                    phase_z = (1 if z[0] < 0 else -1) if z[2] else 0
                    real = (1,0,-1,0)[(1+phase_l-phase_z) % 4]
                    work[z] += F(real*l[0],2*h)
            if size(z) > K:
                continue
            assert (p in "ABCD") == (r0 in "ABCD")
            if p in "ABCD" and l[i]:
                assert p+r0 in ("AB","BA","CD","DC")
                raw[z][j] += alpha*beta*l[i]
            elif p in "XM" and l[i]:
                assert z[1] == 0 and j == 1 and p == "X"
    assert dict(work) == {(s*h,0,u):F(1 if not u else -1,2)
                          for s in (-1,1) for u in (0,s*t)}
    weights = Counter()
    assert len(raw) == 2*m*(2*m-1)**2
    for i,p,r0 in product(range(m),range(len(y)),range(len(y))):
        k = (x[i],-y[p],-y[r0])
        amp = F(c[p]*c[r0]*xs*x[i],m)
        assert raw[k] == [0,amp/y[p],-amp/y[r0]]
        assert raw[minus(k)] == [-z for z in raw[k]]
        assert dot(k,raw[k]) == 0
        label = (k[0]//qx%m, -k[1]//q%m, -k[2]//q%m)
        assert label == ((2*i+1)%m,p%m,r0%m)
        weights[label] += 2*dot(raw[k],raw[k])/m**4  # R^4 omitted
    D = m**3
    assert len(weights) == D and 4*m < D
    unit = F(40*qx*40,42)**2
    assert min(weights.values()) >= unit
    assert max(weights.values()) <= 4*F(42,40)**4*unit
    assert sum(weights.values()) < F(241,100)*D*unit
    assert F(100*qx*qx,1)/unit < F(7,100)
    print(f"d={d} m={m} qx={qx} q={q} signed_pairs={len(waves)**2} rank={D}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled.")
    for args in ((4,5),(5,7),(9,5),(18,5),(32,7),(65,5)):
        check(*args)
