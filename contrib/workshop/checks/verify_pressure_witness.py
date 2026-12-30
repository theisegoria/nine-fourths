# SPDX-License-Identifier: Apache-2.0
"""Verify an exact real-rational hidden tensor correction for a sphere sample."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

K = 1600
ZERO = (0,0,0)
ZERO6 = (0,)*6
E = ((1,0,0),(0,1,0),(0,0,1))
BOX = ((48,60,5),(49,50,70),(50,49,70),(50,50,25),(50,55,10))
LENGTHS = (77,99,99,75,75)


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def scale(c,v):
    return tuple(c*x for x in v)


def neg(v):
    return scale(-1,v)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def size(k):
    return max(map(abs,k))


def outer(u,v):
    return tuple(u[i]*v[j] for i in range(3) for j in range(i,3))


def sym(u,v):
    return add(outer(u,v),outer(v,u))


def put(field,k,u):
    assert k not in field and neg(k) not in field
    assert dot(k,u) == 0 and k != ZERO
    field[k] = field[neg(k)] = u


def stress(field):
    result = defaultdict(lambda: ZERO6)
    for k,u in field.items():
        for l,v in field.items():
            if abs(k[0]+l[0]) > K:
                continue
            r = add(k,l)
            if r != ZERO and size(r) <= K:
                result[r] = add(result[r],outer(u,v))
    return {k:u for k,u in result.items() if u != ZERO6}


def box(B):
    # Householder reflection. Drop the common velocity scale K^-6.
    P = {}
    h = (1,0,0,0,0)
    g = tuple(F(x,64) for x in (B,1,1,27,58))
    assert dot(g,g) == dot(h,h) == 1 and 64*dot(g,h) == B
    for k,t,p,q in zip(BOX,LENGTHS,g,h):
        assert 48 <= k[0] < 64 and 48 <= k[1] < 64
        assert 5 <= k[2] <= 80 and k[2] % 5 == 0
        assert dot(k,k) == t*t
        a = add(scale(t,E[2]),neg(k))
        u,v = (add(e,scale(F(-2*dot(a,e),dot(a,a)),a)) for e in E[:2])
        assert dot(u,u) == dot(v,v) == 1 and dot(u,v) == 0
        assert dot(k,u) == dot(k,v) == 0
        put(P,k,scale(F(1,t),add(scale(p,u),scale(q,v))))
    assert sum(dot(k,k)*dot(u,u) for k,u in P.items()) == 4
    return P


def frame(k):
    assert k[0]
    return ((-F(k[1],k[0]),1,0),(-F(k[2],k[0]),0,1))


def reduce_vec(v,rows):
    coeff = ZERO6
    for index,basis,combination in rows:
        c = v[index]
        coeff = add(coeff,scale(c,combination))
        v = add(v,scale(-c,basis))
    return v, coeff


def correction(S):
    # Interleave the center positions to avoid unnecessary degeneracies.
    from random import Random
    centers = list(product(range(8*K,23*K,2*K),repeat=3))
    Random(19).shuffle(centers)
    start = len(centers)
    W = {}
    for r,y in sorted(S.items()):
        if r < ZERO:
            continue
        assert S[neg(r)] == y and size(r) < K//10 and r[2] % 5 == 0
        rows,choice = [],[]
        while len(rows) < 6:
            c = centers.pop()
            k = add(neg(c),r)
            for u,v in product(frame(c),frame(k)):
                w,coeff = reduce_vec(sym(u,v),rows)
                if w == ZERO6:
                    continue
                pivot = next(j for j,x in enumerate(w) if x)
                t = F(1,w[pivot])
                comb = add(tuple(int(j == len(rows)) for j in range(6)), neg(coeff))
                rows.append((pivot,scale(t,w),scale(t,comb)))
                choice.append((c,k,u,v))
                break
        residue,coeff = reduce_vec(neg(y),rows)
        assert residue == ZERO6
        for weight,(c,k,u,v) in zip(coeff,choice):
            if not weight:
                continue
            put(W,c,u)
            put(W,k,scale(weight,v))
    print("centers used",start-len(centers),"signed new waves",len(W))
    return W


def outside(U):
    """Pressure outside the cube. All amplitudes here have rational scale."""
    p = defaultdict(F)
    for k, u in U.items():
        for l, v in U.items():
            r = add(k, l)
            if size(r) > K:
                p[r] -= F(dot(r, u)*dot(r, v), dot(r, r))
    return {k: x for k, x in p.items() if x}


def exterior():
    # Exact antipodal pairs for the two bits. Use independent rational
    # amplitudes in the in-plane low background. These amplitudes cannot
    # affect sign dependence. Real and imaginary parts enter linearly in
    # every low-high product. A common translation multiplies each
    # pressure coefficient by its own fixed phase.
    means = []
    for bit in (-1, 1):
        pressures = []
        for sign in (-1, 1):
            U = {k: scale(sign, v) for k, v in box(bit).items()}
            put(U, (0, 0, 3*K), E[0])
            put(U, (K//2, 0, -3*K), scale(bit, E[1]))
            put(U, (K//2, 0, 0), E[1])
            for j in range(1, 5):
                put(U, (0, 0, 15*j), scale((-1)**j, E[0]))
            for ell in (1, 2, 4, 8):
                put(U, (0, 0, 3*ell), E[0])
                put(U, (2*ell, 0, ell), E[1])
                put(U, (2*ell, 0, 4*ell), E[1])
            pressures.append(outside(U))
        x, y = pressures
        assert x != y
        means.append({k: (x.get(k, 0) + y.get(k, 0))/2 for k in x.keys() | y.keys()
                      if x.get(k, 0) + y.get(k, 0)})
    assert means[0] == means[1]
    print("common affine offset for every exterior pressure on the test pairs OK")


def verify():
    costs = []
    for B in (-1,1):
        P = box(B)
        S = stress(P)
        assert 0 < len(S) <= 50
        W = correction(S)
        assert all(7*K < size(k) < 23*K and k[2] % 5 == 0 for k in W)
        assert not stress({**P,**W})
        cost = sum(dot(k,k)*dot(v,v) for k,v in W.items())
        costs.append(cost)
        print("B",B,"tensor entries cancelled",6*len(S))
    peak = max(costs)
    for cost in costs:
        power = (peak-cost)/(2*(30*K)**2)
        assert power >= 0 and cost+2*(30*K)**2*power == peak
    print("common gradient padding and pressure cancellation exact")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use ordinary Python so assertions are enabled.")
    exterior()
    verify()
