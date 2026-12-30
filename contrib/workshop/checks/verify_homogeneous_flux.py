# SPDX-License-Identifier: Apache-2.0
"""Independent tests of the homogeneous pair, using the four pressure packets.

The support and uniform-translation tests use integer arithmetic. The
direct Fourier products and the sign selection use complex floating point.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path
from math import sqrt
from cmath import exp

if not __debug__:
    raise SystemExit("Run without -O")

ref = run_path(str(Path(__file__).with_name("verify_pressure_curvature.py")))
build, N, close, add, dot, norm, inner, scale, sub = [
    ref[k] for k in ("build", "convection", "asserted_close", "add", "dot",
                     "norm", "inner", "scale", "sub")]
A, B, O = (ref[k] for k in ("A", "B", "O"))


def fields(m):
    low, high, tags = build(m)
    X = {k:v for k,v in low.items() if tags[k]==ref["M0"]}
    w = {}
    for i,d,e in product(range(m), range(2*m-1), range(2*m-1)):
        x,y,z = (7*j for j in (40*m+2*i+1,40*m+d,40*m+e))
        assert x%2 == 1 and not any(t%7 for t in (x,y,z))
        b = (m**(-2/3)/m**3 * min(d+1,2*m-1-d)*min(e+1,2*m-1-e)*280*m*x)
        w[x,y,z] = (0,b/y,-b/z)
        assert abs(dot((x,y,z),w[x,y,z]))<1e-9
    return X, high, w


def support(m):
    X,H,w = fields(m)
    marker = scale(15,A)
    assert marker not in X
    tiny = set(X)|{marker,scale(-1,marker)}
    large = set(w)|{scale(-1,k) for k in w}
    assert all(any(x%7 for x in k) for k in tiny)
    assert max(max(map(abs,k)) for k in tiny)*2 < min(min(map(abs,k)) for k in large)
    assert all(k[0]%2 and not any(x%7 for x in k) for k in large)
    assert not (large & tiny or large & H.keys())
    assert len(large)==2*m*(2*m-1)**2
    # Each real character pair has variance 1/2 after uniform translation.
    # Only equal +/- labels have any nonzero second moment. 2K+1 points
    # in each coordinate suffice for these degree-two Fourier products.
    grid=2*448*m+1
    assert len({tuple(x%grid for x in k) for k in large|tiny})==len(large|tiny)
    assert sum(s for s in (1,-1))==0
    # No translated marker takes part in a working background triad.
    for k in tiny:
        if add(marker,k) in tiny:
            # Axial sums such as 3a+12a=15a do close. They have no advection.
            assert dot(k,B)==dot(add(marker,k),B)==0
    print("characters",m,len(large),"separated")


def sign_copy(m,w):
    R = m**(-1/3)
    total = sqrt(2*sum(norm(v)**2 for v in w.values()))
    rg = Random(157)
    for _ in range(20):
        signs = {k:rg.choice((-1,1)) for k in w}
        P = {k:scale(signs[k]*R/total,v) for k,v in w.items()}
        P.update({scale(-1,k):v for k,v in list(P.items())})
        f2 = {}
        for p,a in P.items():
            for q,b in P.items():
                k = add(p,q)
                f2[k] = f2.get(k,0)+dot(a,b)
        moment=sum(x*x for x in f2.values())
        if moment <= 12*R**4:
            close(f2[O],R**2)
            print("fourth moment / R^4",round(moment/R**4,6))
            return P,signs,total
    raise AssertionError("No acceptable signs for the finite example")


def numerical():
    m=3
    K=448*m
    X,H,w = fields(m)
    P,signs,total=sign_copy(m,w)
    NX = N(X)[0]
    marker = scale(15,A)
    theta=(.037,.021,-.051)
    phase=lambda k:exp(1j*dot(k,theta))
    translate=lambda U:{k:scale(phase(k),v) for k,v in U.items()}
    R=m**(-1/3)
    pairings={False:0,True:0}
    for sig in (1,-1):
        Z=X|{scale(t,marker):scale(sig/3,B) for t in (1,-1)}
        L=translate(Z|P)
        z,w0=[dot(scale(1/3,B),L[scale(t,A)]) for t in (3,15)]
        z*=3**(1/3)
        close(w0*z.conjugate()**5,sig)
        Y0,p0=N(L)
        nu=1/sum(dot(k,k)*norm(a)**2 for k,a in (L|H).items())
        refY={}
        for hard in (False, True):
            beta=sig if hard else 1
            U=L|translate({k:scale(beta**(k[0]%2),v) for k,v in H.items()})
            Y,p=N(U)
            for k,v in U.items():
                close(inner(v,Y.get(k,O)).real,inner(X.get(k,O),NX.get(k,O)).real)
            for k in Y.keys()|Y0.keys():
                if max(map(abs,k))>K:
                    continue
                close(p.get(k,0),p0.get(k,0))
                y=Y.get(k,O)
                t=sub(y,Y0.get(k,O))
                d=add(y,scale(nu*dot(k,k),L.get(k,O)))
                if not hard:
                    refY[k]=d
                else:
                    for i,j in product(range(3),repeat=2):
                        close(d[i]*d[j].conjugate(),refY[k][i]*refY[k][j].conjugate())
                if k in w:
                    pred=scale(1j*signs[k]*total/R,L[k])
                    close(norm(sub(t,scale(beta,pred))),0)
                    pairings[hard]+=signs[k]*inner(L[k],t).imag
                elif scale(-1,k) not in w:
                    close(norm(t),0)
    close(pairings[True],0)
    close(pairings[False],R*total)
    print("translation, marker, mode work, pressure, covariance and prediction passed")


def fourth_moment():
    # Sharp combinatorial count for a vector-valued random sign sum.
    vs=((1,2,3),(3,2,1),(1,-4,1),(3,2,-1),(0,2,-3))
    v2=sum(dot(v,v) for v in vs)
    moment=0
    for e in product((-1,1),repeat=len(vs)):
        u=tuple(dot(e,c) for c in zip(*vs))
        moment+=Q(dot(u,u)**2,2**len(vs))
    assert moment<=3*v2**2
    assert moment==v2**2+4*sum(dot(v,u)**2 for i,v in enumerate(vs) for u in vs[:i])


if __name__ == "__main__":
    fourth_moment()
    for m in (3,5,7,11):
        support(m)
    numerical()
