# SPDX-License-Identifier: Apache-2.0
"""Shell covariance witnesses. Python 3 standard library, no repository imports."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import sqrt


if not __debug__:
    raise SystemExit("Run without -O")


def dot(u,v):
    return sum(x*y for x,y in zip(u,v))


def scale(a,u):
    return tuple(a*x for x in u)


def add(u,v):
    return tuple(x+y for x,y in zip(u,v))


def near(x,y):
    assert abs(x-y) < 2e-8*(1+abs(y)), (x,y)


def norm2(v):
    return sum(abs(x)**2 for x in v)


def envelope(m,thin):
    l = range(2*m-1)
    I = [m-1] if thin else list(range(m))
    A = {}
    for i,d,e in product(I,l,l):
        x,y,z = 7*(40*m+2*i+1), 7*(40*m+d), 7*(40*m+e)
        c = min(d+1,2*m-1-d)*min(e+1,2*m-1-e)
        U = (0,Q(1,y),-Q(1,z))
        A[x,y,z] = scale(Q(c*280*m*x,m),U)
        assert dot(A[x,y,z],(x,y,z)) == 0
    xs = max(x for x,y,z in A)
    low, high = 280*m, 294*m-14
    a,b,c = (xs,low,high), (xs,high,low), (xs,low,low)
    weight = sum(norm2(v) for v in A.values())
    off = -sum(v[1]*v[2] for v in A.values())/weight
    mix = (Q(1,2)-off)/(Q(1,2)-Q(low*high,low*low+high*high))
    assert 0 < mix < 1
    B = {a:weight*mix/2, b:weight*mix/2, c:weight*(1-mix)}
    for i,j in product(range(3),repeat=2):
        val = sum(v[i]*v[j] for v in A.values())
        check = sum(s*A[k][i]*A[k][j]/norm2(A[k]) for k,s in B.items())
        assert val == check
    if thin:
        assert {max(k) for k in A} == {xs}
    return I,A,B,weight


O=(0,0,0)
a,b,c=(-1,2,-2),(-2,1,2),(2,2,1)


def fields(m,thin,sign,use_sparse):
    K=448*m
    I,A,B,weight = envelope(m,thin)
    lam=m**(1/3)/sqrt(2*weight)
    D={k:scale(lam,v) for k,v in A.items()}
    S={k:scale(lam*sqrt(s/norm2(A[k])),A[k]) for k,s in B.items()}
    raw_copy={k:add(D[k],S.get(k,O)) for k in A}
    pm=m**(-2)/sqrt(2*sum(norm2(v) for v in raw_copy.values()))
    low,high,ref={},{},{}
    waves=set()

    def set_pair(field,k,v):
        assert k not in waves and scale(-1,k) not in waves
        assert abs(dot(k,v))<1e-9
        waves.update((k,scale(-1,k)))
        field[k]=v
        field[scale(-1,k)]=tuple(t.conjugate() for t in v)

    l=1
    while l**3<=m:
        w=(3*l)**(-1/3)
        vel=scale(w/3,b)
        if l==1:
            vel=add(vel,scale(sign/3,c))
        set_pair(low,scale(3*l,a),vel)
        for q,r,work in ((1,w/3,.5),(4,-1j*w/12,-.5)):
            k=scale(l,add(scale(q,a),scale(2,b)))
            set_pair(low,k,scale(r,c))
            ref[k]=ref[scale(-1,k)]=work
        l*=2
    for k,v in raw_copy.items():
        set_pair(low,k,scale(pm,v))
    near(2*sum(norm2(low[k]) for k in A),m**(-4))
    for i,j in product(range(3),repeat=2):
        near(sum((D[k][i]-S.get(k,O)[i])*low[k][j] for k in A),0)

    def two(t):
        r=min(t,m-1)
        return (7*(20*m+r),7*(20*m+t-r))

    for group,k in enumerate([None]+list(B)):
        sq=lam/2 if k is None else sqrt(norm2(S[k])/norm2((0,1/k[1],-1/k[2])))/(2*280*m*k[0])
        for copy in (0,1):
            B0=3*(1+2*group+copy)*K
            s=sign if (k is not None)==use_sparse else (-1)**copy
            g=sqrt(sq)
            if k is None:
                for d,t in product(range(2*m-1),range(m)):
                    y,u=7*(40*m+d),7*(20*m+t)
                    wp=g*(min(d+1,2*m-1-d)/m)*(280*m/y)
                    set_pair(high,(0,y,B0+u),(wp,0,0))
                    set_pair(high,(0,B0+u,y),(-wp,0,0))
                for i,t in product(I,range(m)):
                    x,u=7*(40*m+2*i+1),7*(20*m+t)
                    set_pair(high,(x,0,-B0+u),(0,g*s,0))
                    set_pair(high,(x,-B0+u,0),(0,0,g*s))
            else:
                x,y,z=k
                yt,yu=two(y//7-40*m)
                zt,zu=two(z//7-40*m)
                set_pair(high,(0,y,B0+zt),(g*280*m/y,0,0))
                set_pair(high,(x,0,-B0+zu),(0,g*s,0))
                set_pair(high,(0,B0+yt,z),(-g*280*m/z,0,0))
                set_pair(high,(x,-B0+yu,0),(0,0,g*s))
    assert all(2*K<max(map(abs,k))<25*K for k in high)
    return low,high,ref,D,S


def verify(thin):
    m=3
    K=448*m
    powers=None
    for sign in (1,-1):
        for easy in (True,False):
            L,H,ref,D,S=fields(m,thin,sign,easy)
            U=L|H
            energy={k:norm2(v) for k,v in U.items()}
            if powers is None:
                powers=energy
            else:
                assert powers==energy
            nu=1/sum(dot(k,k)*r for k,r in powers.items())
            sig=dot(L[scale(3,a)],b)*dot(L[scale(3,a)],c).conjugate()*3**(1/3)/9
            near(sig,sign)

            # Direct raw ordered convolution tests every measured hidden
            # response, including all longitudinal components, and every
            # occupied real work, without assuming a triad classification.
            raw=defaultdict(lambda:O)
            work=defaultdict(float)
            for k,v in U.items():
                for l,w in U.items():
                    u=dot(v,l)
                    if not u:
                        continue
                    r=add(k,l)
                    if r in U:
                        work[r]+=(1j*u*sum(a*b.conjugate() for a,b in zip(w,U[r]))).real
                    if k in H and l in H and max(map(abs,r))<=K:
                        raw[r]=add(raw[r],scale(u,w))
            for k in U:
                near(work[k],ref.get(k,0))
            T=S if easy else D
            for k in set(raw)|set(T):
                expected=scale(sign,T[k]) if k in T else scale(-sign,T.get(scale(-1,k),O))
                near(norm2(add(raw[k],scale(-1,expected))),0)
                near(dot(raw[k],k),0)

            Y={k:add(scale(1j*sign,T.get(k,O)),scale(nu*dot(k,k),L[k])) for k in D}
            YY=[sum(Y[k][i]*Y[k][j].conjugate() for k in D)
                for i,j in product(range(3),repeat=2)]
            YL=[sum(Y[k][i]*L[k][j].conjugate() for k in D)
                for i,j in product(range(3),repeat=2)]
            if easy:
                refYY,refYL=YY,YL
            else:
                for x,y in zip(YY+YL,refYY+refYL):
                    near(x,y)
    print("thin" if thin else "thick", "ordered convection, modal work, sign and shell tensors OK")


if __name__=="__main__":
    for thin in (False,True):
        for m in (3,5,9):
            envelope(m,thin)
        verify(thin)
    assert (294*1025)**2*3 < (512*1024)**2
