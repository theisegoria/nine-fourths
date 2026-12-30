# SPDX-License-Identifier: Apache-2.0
"""Rational controls for PRESSURE_READINGS.md. Python 3.10+."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from random import Random


def exp_upper(x):
    """Taylor sum plus geometric upper tail through nonnegative x<=6."""
    assert 0 <= x <= 6
    term = total = F(1)
    for j in range(1,33):
        term *= x/j
        total += term
    return total+term*x/(33-x)


def risk():
    m2 = F(22,3)
    y = 2*F(22,7)*m2
    scale = 10**8
    upper_root = F(isqrt(y.numerator*scale**2//y.denominator)+1,scale)
    assert upper_root**2 > y
    lower = 0
    for i in range(1,301):
        t = F(i,50)
        # cosh t <= (upper bound on exp t + reciprocal of a lower bound)/2.
        cosh_u = (exp_upper(t)+1/(1+t+t*t/2+t**3/6+t**4/24+t**5/120+t**6/720))/2
        value = 1/(exp_upper(t*t/(2*m2))*cosh_u)
        lower += value.numerator*scale//value.denominator
    result = (F(lower,50*scale)*2/upper_root/exp_upper(m2/2))
    assert result > F(1,100)
    print("certified projection risk above", result.numerator*10**7//result.denominator/10**7)


def sub(k,l):
    return tuple(a-b for a,b in zip(k,l))


def neg(k):
    return tuple(-x for x in k)


def add(k,l):
    return sub(k,neg(l))


def dot(k,l):
    return sum(a*b for a,b in zip(k,l))


def sq(k):
    return dot(k,k)


def size(k):
    return max(map(abs,k))


def positive(k):
    return max(k,neg(k))


def verify(K,p):
    assert K % 200 == 0
    M = K//100
    box = list(product(range(3*M,4*M), range(3*M,4*M), range(5,5*M+1,5)))
    assert len(box) == M**3
    marker = (K//2,0,0)
    a = (0,0,3*K)
    d = sub(marker,a)
    low = {marker} | {(0,0,15*j) for j in range(1,p+1)}
    ell = 1
    while ell**3 <= K:
        for k in ((0,0,3*ell),(2*ell,0,ell),(2*ell,0,4*ell)):
            assert k not in low
            low.add(k)
        ell *= 2
    occupied = low | set(box) | {a,d}
    occupied |= set(map(neg, occupied))
    for k in box:
        for r,u,v in ((add(d,k),d,k),(sub(a,k),a,neg(k))):
            assert 2*K < size(r) < 4*K
            pairs = {z for z in occupied if sub(r,z) in occupied}
            assert pairs == {u,v}
        assert sq(a)-F(dot(a,k)**2,sq(k)) > F(19,10)**2*K*K
        A = [x-F(dot(a,k)*y,sq(k)) for x,y in zip(a,k)]
        D = [x-F(dot(d,k)*y,sq(k)) for x,y in zip(d,k)]
        assert dot(A,D) < 0 and 4*dot(A,D)**2 > sq(A)*sq(D)
        for V in ((k[1],-k[0],0), (0,k[2],-k[1])):
            assert dot(V,k) == 0
            r = add(d,k)
            assert dot(r,V)*r[1] == dot(d,V)*k[1]
            r = sub(a,k)
            assert dot(r,V)*r[0] == -dot(a,V)*k[0]
    assert (0,0,120*(5*M-5*M//2)) == a
    # Graph of pressure pairs, each undirected edge assigned to its
    # earlier endpoint. Check no two later neighbors for one reading.
    graph = defaultdict(dict)
    for i,j in combinations(range(len(box)),2):
        for k in (positive(add(box[i],box[j])), positive(sub(box[i],box[j]))):
            assert size(k) <= K and i not in graph[k]
            graph[k][i] = j
    rng = Random(K)
    keys = list(graph)
    for count in range(1,8):
        for _ in range(15):
            selected = rng.sample(keys,count)
            colors = {}
            for i in reversed(range(len(box))):
                banned = {colors[graph[w][i]] for w in selected if i in graph[w]}
                colors[i] = min(set(range(count+1))-banned)
            assert all(colors[i] != colors[j] for w in selected for i,j in graph[w].items())
            assert max(list(colors.values()).count(c) for c in range(count+1))*(count+1) >= len(box)
    # Verify new carrier interval separation in maximum norm by
    # bounding boxes. New sidebands have radius K, padding radius zero.
    new = [((0,0,8*K),K),((0,8*K,0),K),((8*K,0,0),K),((24*K,0,0),0)]
    new += [(neg(v),r) for v,r in new]
    for v,r in new:
        assert size(v)-r-3*K >= 4*K
        for w,s in new:
            assert (size(add(v,w))+r+s <= 2*K or size(add(v,w))-r-s >= 6*K)
    print(f"K={K} p={p} D={M**3} pressure frequencies={len(graph)} pairs isolated and colored")


def first_distinguishing_degree(K,p):
    """Solve the sign and axial closure test with zero additional factors."""
    # For one d and one a and one opposite marker, only signed axial
    # sums of 15 j remain in the third component.
    counts = defaultdict(int)
    for signs in product((-1,1),repeat=p):
        z = sum((j+1)*sgn for j,sgn in enumerate(signs))
        counts[z] += 1
        assert (z - p*(p+1)//2) % 2 == 0
    assert bool(counts[0]) == (p % 4 in (0,3))
    zero_sum = p % 4 in (0,3)
    d0 = p+3 if zero_sum else p+5
    if not zero_sum:
        # Pick a signed sum of +/-1. Add -12 and -3 axial frequencies.
        assert counts[1] and 15-3*4-3 == 0
        assert 4**3 <= K
    print(f"p={p} degree witness={d0}")


def triads(K,p):
    M = K//100
    a = (0,0,3*K)
    r = (K//2,0,0)
    d = sub(r,a)
    fixed = {(0,0,15*j) for j in range(1,p+1)}
    X = set()
    imag = set()
    ell = 1
    while ell**3 <= K:
        X.update(((0,0,3*ell),(2*ell,0,ell),(2*ell,0,4*ell)))
        imag.add((2*ell,0,4*ell))
        ell *= 2
    box = set(product(range(3*M,4*M),range(3*M,4*M),range(5,5*M+1,5)))
    lows = X | fixed | box | {r}
    hidden = {a,d,neg(a),neg(d)}
    lows |= set(map(neg,lows))
    occ = lows | hidden
    # Hidden-hidden advection reaches just +/- the marker.
    for k in hidden:
        for l in lows:
            assert size(add(k,l)) > K
        for l in hidden:
            if size(add(k,l)) <= K:
                assert add(k,l) in {r,neg(r),(0,0,0)}
    assert not {k for k in lows if sub(r,k) in lows}
    # Every triad involving a non-real wave belongs to X. Every
    # closed triple with a hidden wave belongs to {a,d,-r} up to sign.
    for k in imag | hidden:
        for u in occ:
            v = neg(add(k,u))
            if v in occ:
                if k in imag:
                    assert positive(u) in X and positive(v) in X
                else:
                    assert {positive(j) for j in (k,u,v)} == {a,d,r}
    first_distinguishing_degree(K,p)


def axial_pressure(M):
    # Arbitrary Gaussian-integer data at the positive waves. For ik
    # and il, their real complex inner product is the two-component dot.
    rng = Random(M)
    coeff = {(i,j,k):(rng.randrange(-50,50),rng.randrange(-50,50))
             for i,j,k in product(range(M),repeat=3)}
    pressure = defaultdict(int)
    for i,j in product(range(M),repeat=2):
        for k in range(M):
            for l in range(k):
                pressure[k-l] -= 2*dot(coeff[i,j,k],coeff[i,j,l])
    line_sum = sum(sum(coeff[i,j,k][t] for k in range(M))**2
                   for i,j,t in product(range(M),range(M),range(2)))
    assert line_sum+sum(pressure.values()) == sum(sq(v) for v in coeff.values())


def weight_box():
    # Enclose the two limiting means on 64^3 equal cells using
    # numerator and denominator extrema. All arithmetic is integer
    # until converting the final certified upper bound for display.
    n, scale = 64, 10**12
    lo,hi = 0,0
    for i,j in product(range(n),repeat=2):
        a = (3*n+i)**2+(3*n+j)**2
        b = (3*n+i+1)**2+(3*n+j+1)**2
        for k in range(n):
            lo += scale*n*n*a//(b+25*(k+1)**2)**2
            hi += scale*(n*n*b)**2//(a+25*k*k)**4+1
    ratio = F(hi*scale*n**3,lo**2)-1
    assert ratio < F(27,100)
    print("relative weight variance upper bound", float(ratio))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use ordinary Python so assertions are enabled.")
    risk()
    weight_box()
    for m in (4,6,12):
        axial_pressure(m)
    for args in ((400,4), (600,7), (800,9)):
        verify(*args)
        triads(*args)
    for p in range(4,17):
        first_distinguishing_degree(2000,p)
