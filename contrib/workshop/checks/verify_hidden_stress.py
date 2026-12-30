# SPDX-License-Identifier: Apache-2.0
"""Independent rational controls on the narrow hidden stress argument."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise SystemExit("Run without -O")


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def scale(c,u):
    return tuple(c*x for x in u)


def outer(a,b):
    return tuple(x*y for x in a for y in b)


def sym(a,b):
    return add(outer(a,b),outer(b,a))


def direct(K,B):
    zero=(0,0,0)
    E=[(1,0,0),(0,1,0),(0,0,1)]
    H={}
    expected={}
    for j in range(3):
        for sign in (1,-1):
            H[scale(sign*B,E[(j+1)%3])]=scale(Q(1,2), E[j])
    for k in product(range(-K,K+1),repeat=3):
        if k==zero:
            continue
        linear=(0,)*9
        for j in range(3):
            a=E[(j+1)%3]
            # Conjugacy is exact for this real even choice.
            b=tuple(Q((i+2)*(j+3)+dot(k,k)+k[i]*k[j],1+abs(k[i]))
                    if not a[i] else 0 for i in range(3))
            term=add(b,scale(dot(k,a)*dot(k,b)/(B*B-dot(k,a)**2),a))
            linear=add(linear,sym(E[j],term))
            for sign in (1,-1):
                key=add(k,scale(sign*B,a))
                v=add(b,scale(-dot(k,b)/(sign*B+dot(k,a)),a))
                assert key not in H and dot(key,v)==0
                assert 2*K<max(map(abs,key))<=B+K
                assert 2*dot(v,v)<=3*dot(b,b)
                H[key]=v
        expected[k]=linear
    coefficients=defaultdict(lambda:(0,)*9)
    for k,v in H.items():
        assert H[scale(-1,k)]==v
        for l,w in H.items():
            key=add(k,l)
            if key==zero or max(map(abs,key))>K:
                continue
            # A central mode is a signed coordinate vector times B.
            source=sum(1 for x in k if abs(x)==B)==1 and dot(k,k)==B*B
            target=dot(l,l)==B*B and max(map(abs,l))==B
            assert any(x*y<0 and abs(x)>=B-K and abs(y)>=B-K for x,y in zip(k,l))
            if source or target:
                coefficients[key]=add(coefficients[key],outer(v,w))
    assert dict(coefficients)==expected
    print("ordered narrow packet terms exact",K,B,len(H))


def bounds():
    # Certify the stated decimal/radical comparisons by rational brackets.
    assert Q("1.414")**2 < 2 < Q("1.415")**2
    assert (Q("1.414")-Q(1,4))*Q(7,8)>1
    assert Q(7,32)*(Q("1.415")+Q(3,4)) < Q(1,2)
    assert Q(21,32)<1 and Q(99,4)<25
    assert Q("1.733")**2 > 3 and Q("4.243")**2 > 18
    assert (4*Q("1.733")+Q("4.243")/2)**2<82
    assert Q(972000,10**12)<Q(1,10**6)
    assert 4*648*Q(1,10**6) < Q(1,64)
    assert 2*Q("1.733")/(10**6-2*Q("1.733")) < Q(1,200000)
    assert Q(1296,200000)<Q(1,8)
    for S in product(range(-3,4),repeat=3):
        l=min(S)
        assert (sum(S)-3*l)**2 <= 6*dot(S,S)
        if l>=0:
            assert 3*dot(S,S)-sum(S)**2 <= 2*sum(S)**2
    print("dual comparisons, contraction, size and smoothing inequalities OK")


def helical():
    # For s=Kx1 the dual strain acts on the vector (1,c,sn).
    for a in range(-5,6):
        c,sn=Q(1-a*a,1+a*a), Q(2*a,1+a*a)
        u=(Q(1),c,sn)
        H=((0,c,sn),(c,0,0),(sn,0,0))
        assert tuple(dot(r,u) for r in H)==u
        assert dot(u,(0,-sn,c))==0
        assert dot(u,(-3*c,3,0))==0
        assert dot((0,-2*sn,2*c),(0,-sn/2,c/2))==1
    print("helical dual, divergence and phase tests OK")


if __name__=="__main__":
    bounds()
    direct(1,4)
    direct(2,7)
    helical()
