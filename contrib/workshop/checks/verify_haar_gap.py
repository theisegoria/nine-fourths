# SPDX-License-Identifier: Apache-2.0
"""Independent Haar calculation using left and right unit quaternions.

The angular moments are also computed directly from orthogonal fourth
moments, with complex pairings. All checks use the Python standard library.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import prod

if not __debug__:
    raise SystemExit("Run with assertions enabled")

BETA = (0, 1, -1, 2)
SWAP = (1, 0, 3, 2)
PAIRS = [((0,1),(2,3)), ((0,2),(1,3)), ((0,3),(1,2))]
ACTIVE = (-2, -1, 1, 2)


def sign(pi):
    inv = sum(x>y for i,x in enumerate(pi) for y in pi[i+1:])
    return 0 if len(set(pi)) < 4 else (-1)**inv


def conj(w):
    return tuple(SWAP[i] for i in w)


def moment(w, sigma):
    u, v = zip(*w)
    sr = sum((5 if p==q else -1)
             * all(u[i]==SWAP[u[j]] for i,j in p)
             * all(v[i]==SWAP[v[j]] for i,j in q)
             for p,q in product(PAIRS, repeat=2))
    return F(sr,72)+F(sigma*sign(u)*sign(v),24)


def terms(r):
    return [((i,j),(2,k)) for i,j,k in product(range(2),range(4),range(4))
            if i-BETA[j]!=0 and i-BETA[j]+1-BETA[k]==r]


def fourth(r,sigma):
    return sum(moment([x,y,conj(z),conj(w)],sigma)
               for (x,y),(z,w) in product(terms(r), repeat=2))


def qmul(i,j):
    """Quaternion basis products e_i e_j = sign * e_k."""
    if not i or not j:
        return 1, i+j
    if i==j:
        return -1, 0
    return (1 if (j-i)%3==1 else -1), 6-i-j


def rotation(sigma):
    """Polynomial for W times 2, omitting the two factors of 1/sqrt(2).

    O v = R_sigma(a v b) for independent unit quaternions a,b.
    The fixed reflection R_sigma changes the first coordinate by sigma.
    Every coefficient here is a Gaussian integer, small enough for
    exact arithmetic as a pair of binary integers in a complex value.
    """
    W={(i,j): Counter() for i,j in product(range(4),repeat=2)}
    rows=[{j:1,j+1:(-1j if k else 1j)} for j in (0,2) for k in (0,1)]
    for a,b,v in product(range(4),repeat=3):
        z,k=qmul(a,v)
        w,i=qmul(k,b)
        m=z*w*(sigma if i==0 else 1)
        for h,l in product(range(4),repeat=2):
            W[h,l][a,b+4]+=m*rows[h].get(i,0)*rows[l].get(v,0).conjugate()
    for h in W:
        assert W[conj(h)]=={m:z.conjugate() for m,z in W[h].items()}
    return W


def mul(p,q):
    # Every complex product and sum, including intermediate terms, stays
    # in the exact integer range. A convolution update merges at most
    # four such summands into the next polynomial.
    size=lambda v: sum(abs(z.real)+abs(z.imag) for z in v.values())
    assert size(p)*size(q)<2**49
    r=Counter()
    for u,x in p.items():
        if x:
            for v,y in q.items():
                if y:
                    r[tuple(sorted(u+v))]+=x*y
    return {m:z for m,z in r.items() if z}


def square(p):
    return mul(p,{m:z.conjugate() for m,z in p.items()})


@lru_cache(None)
def spherical(m):
    """Uniform S^3 x S^3 moment for equal degrees in both groups."""
    counts=Counter(m)
    if any(v%2 for v in counts.values()):
        return F(0)
    k=len(m)//2
    assert sum(v for h,v in counts.items() if h<4)==k
    return F(prod(prod(range(1,v,2)) for v in counts.values()),
             prod(range(4,4+k,2))**2)


def norm(p):
    s=F(0)
    for m,z in p.items():
        assert z.imag==0 and int(z.real)==z.real and abs(z.real)<2**40
        s+=spherical(m)*int(z.real)/2**(len(m)//2)
    return s


def table():
    values={}
    fresh={}
    for sigma, expected in [(-1,[1,3,5,3,3,2,3,1]),(1,[1,3,2,3,3,5,3,1])]:
        W=rotation(sigma)
        vals=[]
        for r in range(-3,5):
            p=Counter()
            for x,y in terms(r):
                p.update(mul(W[x],W[y]))
            m=square(p)
            tau=norm(m)
            assert tau==fourth(r,sigma)
            vals.append(tau)
            if r==-2:
                fresh[sigma]=norm(mul(m,m))
        assert [18*z for z in vals]==expected and sum(vals)==F(7,6)
        values[sigma]=vals
    print("PASS quaternion and determinant fourth moments")
    assert fresh=={-1:F(23,450),1:F(11,150)}
    assert fresh[1]-fresh[-1]==F(1,45)
    return values


def work_four():
    out={}
    for sigma in (-1,1):
        W=rotation(sigma)
        X={a:Counter() for a in ACTIVE}
        Z={}
        for i,j in product(range(2),range(4)):
            if (s:=i-BETA[j])!=0:
                X[s].update(W[i,j])
        for j in range(4):
            Z[1-BETA[j]]=W[2,j]
        fs=[]
        for q in range(1,4):
            outq={}
            for t,y in Z.items():
                for a,x in X.items():
                    r=t+a
                    if abs(r+2) <= 2*(3-q):
                        outq.setdefault(r,Counter()).update(mul(x,y))
            Z=outq
            fs.append({m:c for m,c in Z[-2].items() if c})
        a,b,c=fs
        aa=square(a)
        bb=square(b)
        ac=mul(a,{m:z.conjugate() for m,z in c.items()})
        ab=mul(a,{m:z.conjugate() for m,z in b.items()})
        ac={m:z.real for m,z in ac.items() if z.real}
        ab={m:z.imag for m,z in ab.items() if z.imag}
        # |z|^2=t^2 |a|^2 - t^3 Im(ab*) + t^4 (|b|^2/4-Re(ac*)/3).
        # w^2=t^2 |a|^4+...+t^4(9/4 Im(ab*)² + |a|² (|b|²-4/3 Re(ac*))).
        out[sigma]=F(9,4)*norm(mul(ab,ab))+norm(mul(aa,bb))-F(4,3)*norm(mul(aa,ac))
    assert out=={-1:-F(2099,17280),1:-F(457,2160)}
    assert out[1]-out[-1]==-F(173,1920)
    print('PASS order-2 and order-4 work coefficients')


def observation():
    arrays = [((u,v,w),(x,y,z)) for u,v,w in [(1,1j,-1),(1,-1j,1j)]
              for x,y,z in [(0,1,-1),(2,-1,-1)]]
    for phases, d in arrays:
        f = (2-1j,-3j,1+2j)
        H = [[sum((d[k],d[k]*z,f[k]*z,f[k].conjugate())[i]*z**(-BETA[j])
                  for k,z in enumerate(phases)) for j in range(4)] for i in range(4)]
        assert H[0][0] == H[1][1] == 0
        assert sum(sign(p)*H[0][p[0]]*H[1][p[1]]*H[2][p[2]]*H[3][p[3]]
                   for p in permutations(range(4))) == 0
        if max(abs(z) for z in phases) == 1:
            assert all(H[i][j]==H[SWAP[i]][SWAP[j]].conjugate()
                       for i,j in product(range(4),repeat=2))


def bounds(values):
    p=F(15,128)
    laws=[[p*(16*u+v) for u,v in zip(values[s],values[-s])] for s in (-1,1)]
    T=F(595,128)
    assert all(2*sum(law)==T for law in laws)
    L,U=[T-2*law[2] for law in laws]
    peak=max(laws[1])
    assert (L,U,peak)==(F(1375,384),F(25,6),F(205,384))
    assert 1-2*p-F(1,16)-F(1,64)-F(9,32)-F(1,8)-F(1,8)==F(5,32)
    assert 512//8==64 and F(64,16)==4
    assert p*(F(15,4)+16+F(15,1024)+256)+F(7,256)<33
    assert (F(1,16)+32*384)/8<1537
    assert 65*32+1537+4<4096
    assert (8*3)**3*32*F(1,512)**4<F(3,128)**3
    assert 8*16*F(1,256)<1
    # Deterministic terminal triad in doubled units.
    x={1:1,-1:1}
    y={-1:1,0:-1j}
    z={r:sum(x[s]*y.get(r-s,0) for s in x) for r in range(-3,5)}
    assert 2*sum(abs(v)**2 for v in z.values())==8
    assert {r:2*(1j*z[r]*y[r].conjugate()).real for r in y}=={-1:2,0:-2}
    assert F(2,8*64)==F(1,256) and F(8,16*64)==F(1,128)
    assert (20/T-1)**2>F(72,7) and 40**2//16==100
    e=F(1,32)
    t=F(1,50**2)
    for B,lo,hi in [(0,F(794,1000),F(854,1000)),
                     (384,F(96,10000),F(1035,100000))]:
        S=12*T+F(B,4)+e
        easy=L+e+(36*T+F(B,4)+3*e)*t
        hard=U-peak/8-(12*T+100)*t
        a=easy/(T+B+e-2*S*t)
        b=hard/(T+B+e+2*S*t)
        assert a<lo<hi<b
        print("PASS B",B, "bounds",float(a),float(b))
    assert (L+e)/(T+e)<F(31,40)<F(7,8)<(U-peak/8)/(T+e)
    assert F(19,21)==1-values[1][2]/sum(values[1])
    assert F(5,42)==max(values[1])/(2*sum(values[1]))
    assert (F(19,21)-F(5,336)-12*t)/(1+24*t)>F(7,8)
    assert F(7,2)**2>12
    assert (F(7,200)+6*t)/(1-F(7,100))<F(41,1000)
    assert p*F(15,12)-24*p*(16+F(256,16**4))*t>F(1,8)
    assert p*256==30 and F(192,56)*t<F(1,500)
    assert F(7,3)*12**3*4**6/720*t**2*F(500,499)<F(1,250)
    assert 30*(F(255,256*45)-F(173,1920)*t-F(1,250))>F(1,2)
    print("PASS work and lag remainders, samplewise obstruction, two snapshots")


def moments(sigma):
    W=rotation(sigma)
    x={a:Counter() for a in ACTIVE}
    for i,j in product(range(2),range(4)):
        s=i-BETA[j]
        if s:
            x[s].update(W[i,j])
    z={1-t:W[2,j] for j,t in enumerate(BETA)}
    sectors=[]
    for _ in range(2):
        nxt={}
        for s,t in product(x,z):
            nxt.setdefault(s+t,Counter()).update(mul(x[s],z[t]))
        z=nxt
        sectors.append(z)
    assert [sum(norm(square(v)) for v in a.values()) for a in sectors]==[F(7,6),F(7,2)]
    a,c=[sector[-1] for sector in sectors]
    ac=mul(a,{k:v.conjugate() for k,v in c.items()})
    im={k:v.imag for k,v in ac.items() if v.imag}
    return norm(square(im))


def maximum_bounds():
    assert moments(-1)==F(647,7200)<F(3,10)**2
    assert moments(1)==F(79,3600)<F(3,20)**2
    assert 4*F(15,128)*(16*F(3,10)+F(3,320))<F(23,10)
    assert 6+3*(1+F(7,200))**2+2<12
    h=F(1,50)
    T,L,e=F(595,128),F(1375,384),F(1,32)
    for B,tol in [(0,F(795,1000)),(384,F(958,100000))]:
        S=12*T+F(B,4)+e
        R=(L+e+F(23,10)*h+(S+2*e)*h*h)/(T+B+e-2*S*h*h)
        assert R<tol
        print("PASS expected maximum error B",B,"bound",R,float(R))


if __name__=="__main__":
    observation()
    bounds(table())
    work_four()
    maximum_bounds()
