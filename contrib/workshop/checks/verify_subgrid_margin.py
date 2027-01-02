# SPDX-License-Identifier: Apache-2.0
"""Independent stress and interleaving estimates using the Haar checker."""

from collections import Counter
from fractions import Fraction as F
from math import comb
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise SystemExit("Run without -O")

haar_path=Path(__file__).with_name("verify_haar_gap.py")
lib=run_path(str(haar_path))
rotation, mul, square, norm=[lib[k] for k in ("rotation","mul","square","norm")]


def cross():
    for sign in [-1,1]:
        W=rotation(sign)
        c=Counter(W[1,0])
        c.update(W[0,2])
        c={m:v.imag for m,v in c.items()}
        assert norm(square(c))==F(1,4)
        Y=Z=F(0)
        row=[]
        for r in range(-3,5):
            z=Counter()
            for i,j in lib["terms"](r):
                z.update(mul(W[i],W[j]))
            y=mul(c,W[2,lib["BETA"].index(1-r)]) if 1-r in lib["BETA"] else {}
            yz=mul(z,{k:v.conjugate() for k,v in y.items()})
            for f in [lambda v:v.real,lambda v:v.imag]:
                assert norm({m:f(v) for m,v in yz.items()})==0
            v,w=2*norm(square(y)),norm(square(z))
            if y:
                row.append(12*v)
            if r==-1:
                assert 2*(v+w)==(F(13,18) if sign<0 else F(5,9))
                a,b=square(y),square(z)
                rpart={m:v.real for m,v in yz.items() if v.real}
                fourth=4*norm(square(a))+norm(square(b))+4*norm(mul(a,b))+8*norm(square(rpart))
                assert fourth==(F(167,600) if sign<0 else F(43,150))
                assert (v+w)**3>fourth*(F(411,1000) if sign<0 else F(273,1000))**2
            Y+=2*v
            Z+=2*w
        assert row==([1,2,1,2] if sign<0 else [2,1,2,1])
        assert (Y,Z,Y+Z)==(F(1),F(7,3),F(10,3))
    scales=F(17,128)
    assert (Y*scales,Z*scales)==(F(612,4608),F(1428,4608))
    assert (Y+Z)*scales==F(85,192)
    assert (Y+Z)*scales+F(40+102,4)==F(6901,192)
    assert 2*F(198+148,4608)==F(173,1152)
    assert 2*F(108+328,4608)==F(109,576)
    assert 2*F(40,4*4)==5
    print("PASS exact mixed covariance, carrier fourth moments and stress powers")


def qmul(z,w):
    a,b=z
    c,d=w
    return a*c-b*d,a*d+b*c


def symbols():
    # Check both row formulas on a rational unit-circle grid.
    for s in range(-10,11):
        x=F(1-s*s,1+s*s)
        y=F(2*s,1+s*s)
        u,v=qmul((x,y),(x,y))
        for gamma in range(5):
            # Interpolating in gamma (degree <=4) and circle parameter
            # (degree <=16 after clearing denominators).
            t=F(gamma)
            a=(x,y+t/2,x+u,y+v+t/2)
            b=(y+t/2,-x,-y+v-t/2,x-u)
            aa=sum(k*k for k in a)
            bb=sum(k*k for k in b)
            ab=sum(k*l for k,l in zip(a,b))
            assert aa+bb==6+t*t+4*t*y
            assert 4*(aa*bb-ab*ab)==(4+t*t+4*t*y)**2+4
            assert (aa-bb)**2/4+ab*ab==4+t*t+4*t*y
        # Half angle rational here. Passive row factors cohere after common phase.
        r=qmul((x,y),(u,v))
        # Half-phase times (cos t, sin t, cos 3t, sin 3t)
        # equals sum/difference of exp(2it),1,exp(4it),exp(-2it).
        q,w=qmul((u,v),(u,v))
        assert (x*x,x*y)==((u+1)/2,v/2)
        assert (y*x,y*y)==(v/2,(1-u)/2)
        assert (r[0]*x,r[0]*y)==((q+u)/2,(w-v)/2)
        assert (r[1]*x,r[1]*y)==((w+v)/2,(u-q)/2)
    print("PASS active trace, determinant and passive common phase")


def margins():
    a=F(1,2)*(1+F(1,256))
    v=1+16
    for d in [3*a,5*a]:
        r=19+F(3,2)*d
        lower=16*(F(1,4)-F(1,200))-1
        assert lower==F(73,25)
        assert F(274,100)*r<lower*(2*d+v)<=3*(2*d+v)<F(291,100)*r
        assert F(146,10)<lower*(2*d+v)/4<=3*(2*d+v)/4<F(166,10)
        calibrated=2*d+v+F(71,4)+2
        assert 29<lower*calibrated/4<=3*calibrated/4<F(314,10)
        assert 64*d*v>(4*r-2*d-3*v)**2
        assert 16*d*v>(19-d/2)**2
    assert F(63,10)**2<40
    w=3*a/4
    assert 4*F(143,10)*w*v>(19-F(3,10)*w)**2
    # E[(p_2/n)^2+(p_3/n)^2]=762-108/n+3/n^2.
    lo=1+F(87,2)**2/762
    assert lo==F(3539,1016)
    # Verify lower bound for 0<=z=1/n<=1 by inspecting the two coefficients.
    slope=-3*F(87,2)+(lo-1)*108
    quad=F(9,4)-(lo-1)*3
    assert min(slope,slope+quad)>0
    for n in (1,2,4,8,16,32,64):
        raw=sum((24*n+3*i)**2+(9*n+3*i)**2 for i in range(n))
        assert F(raw,n**3)==762-F(108,n)+F(3,n*n)
    print("PASS mask optima and nuclear norm obstruction")


def plus(p,q):
    c=Counter(p)
    c.update(q)
    return c


def times(p,q):
    e=Counter()
    for i,u in p.items():
        for j,v in q.items():
            e[i+j]+=u*v
    return e


def scale(p,k):
    return {i:u*k for i,u in p.items()}


def coeff(p,a,b,j,n):
    # Degree-n Bernstein coefficient on [a,b].
    return sum(c*comb(i,k)*a**(i-k)*(b-a)**k*F(comb(j,k),comb(n,k))
               for i,c in p.items() for k in range(min(i,j)+1))


def certificate():
    y={0:-F(6,4),2:F(1,4)}
    u={0:1}
    h={0:298,1:-42}
    for t in (-55,5,7):
        u=times(u,y)
        h=plus(h,scale(u,t))
    h=plus(h,times({1:1},plus(scale(y,30),scale(times(y,y),-10))))
    q=plus({0:8},y)
    P=plus(scale(times(q,q),15625),scale(times({2:1,1:2,0:2},times(h,h)),-2))
    assert max(P)==14
    m=8
    x=F(17,12)
    assert x*x>2
    lo=min(coeff(P,sign*(2-x+2*x*i/m),sign*(2-x+2*x*(i+1)/m),j,14)
           for i in range(m) for sign in (-1,1) for j in range(15))
    assert lo>526
    A=F(1862,500)
    assert 8*298-4*55+8*5+6*7-12*42+8*30-12*10==1862
    C=F(65,64)
    for mn,beta in [(3,F(96,100)),(F(3539,1016),F(102,100))]:
        k=C*(8+6*beta)-A*A
        assert k>0
        if mn>3:
            assert 4*A*A*mn*F(257,2048)*17>(C*(17+19*beta)-17+k*5*F(257,2048))**2
        for w in [mn*F(257,2048),5*F(257,2048)]:
            assert 4*A*A*w*17>(C*(17+19*beta)-17+k*w)**2
    # Highest harmonic in R D vanishes because of (1,-i) row structure.
    R=[[-1j,-1],[-1,1j]]
    D=[[0,0,1,-1j],[0,0,-1j,-1]]
    assert all(sum(R[i][k]*D[k][j] for k in range(2))==0
               for i in range(2) for j in range(4))
    print("PASS direct spatial dual certificate, 240 Bernstein coefficients")


if __name__=="__main__":
    cross()
    symbols()
    margins()
    certificate()
