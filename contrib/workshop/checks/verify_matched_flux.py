# SPDX-License-Identifier: Apache-2.0
"""Two independent shear banks. Exact support, work, weights and Gram checks.
The complex convolution compares explicit floating-point examples.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import pi, sqrt
from cmath import exp

if not __debug__:
    raise SystemExit("Run without -O")


def signed(k, s):
    return tuple(s * x for x in k)


def add(p, q):
    return tuple(a + b for a, b in zip(p, q))


def dot(p, q):
    return sum(a * b for a, b in zip(p, q))


def waves(J, m):
    """Label each half-spectrum by bank, polarization and integer indices."""
    K = 6 << J
    n = 2 * m - 1
    for a in (1 << j for j in range(J + 1)):
        yield (0, 0, 3*a), ("p", 0, a, 0)
        yield (2*a, 0, a), ("q", 1, a, 0)
        yield (2*a, 0, 4*a), ("r", 1, a, 0)
    for i in range(m):
        for d in range(n):
            yield (5*(8*m+i)+1, 0, 5*(3*m+d)), ("P", 1, i, d)
        yield (5*(9*m+i)+1, 0, 25*m), ("Q", 1, i, 0)
        for t in range(m):
            yield (0, 5*(3*m+i), 3*K+5*(m+t)), ("A", 0, i, t)
            yield (5*(10*m+i), 0, -3*K+5*(m+t)), ("B", 1, i, t)


def setup(J, m):
    K = 6 << J
    assert 100*m <= K and K//3 < 40*m+1
    D = {}
    for k, (bank, ax, i, t) in waves(J, m):
        assert k[ax] == 0 and any(k)
        dist = max(map(abs, k))
        if bank in "AB":
            assert 2*K < dist < 4*K
        else:
            assert dist <= K
        for sign in (-1, 1):
            p = signed(k, sign)
            assert p not in D
            D[p] = (bank, ax, i, t, sign)
    return D


def support(J, m):
    """Exhaust all ordered pairs, with no low-output filter on work."""
    K = 6 << J
    D = setup(J, m)
    works = Counter()
    mixed = Counter()
    for p, (a, axis, i, t, s) in D.items():
        for q, (b, col, j, u, z) in D.items():
            if not q[axis]:
                continue
            k = add(p, q)
            if k in D and D[k][1] == col:
                c, _, l, _, e = D[k]
                assert a == "p" and {b, c} == {"q", "r"} and i == j == l
                assert z == e
                # Multiply the work by 4. The single r coefficient is -i/4,
                # all three real amplitudes give the common factor 1/i.
                works[k] += Q(q[axis], i) * (z if b == "r" else -e)
            if max(map(abs, k)) > K or k[1] == 0:
                continue
            assert {a, b} == {"A", "B"} and s == z
            mixed[k, col] += q[axis]
    assert len(works) == 4*(J+1)
    for k, w in works.items():
        assert w == (2 if D[k][0] == "q" else -2)
    for norm, base in ((lambda k: dot(k, k), 5), (lambda k: max(map(abs, k))**2, 4)):
        changes = Counter()
        for k, w in works.items():
            changes[norm(k)] += w
        assert {r: w for r, w in changes.items() if w} == {
            base: 4, base * 4**(J+1): -4}
    n = 2*m-1
    assert len(mixed) == 4*m*m*n
    for i, j, d, sign in product(range(m), range(m), range(n), (-1, 1)):
        k = signed((5*(10*m+j), 5*(3*m+i), 10*m+5*d), sign)
        c = min(d+1, n-d)
        assert mixed[k, 0] == c*k[1] and mixed[k, 1] == c*k[0]
    print("support", K, m, "signed inputs", len(D), "mixed modes", len(mixed)//2)


def weights(m):
    """Use exact squared lengths with rho=1. Both signs count."""
    n = 2*m-1
    assert sum(min(d+1, n-d)**2 for d in range(n)) == (2*m**3+m)//3
    out = []
    total = Q()
    for i, j in product(range(m), repeat=2):
        a, b = 5*(10*m+j), 5*(3*m+i)
        w = []
        for d in range(n):
            k = (a, b, 10*m+5*d)
            v = (b, a, 0)
            projected = tuple(u-r*Q(dot(v,k), dot(k,k)) for u,r in zip(v,k))
            assert dot(projected, k) == 0
            assert a*projected[1]-b*projected[0] == a*a-b*b
            v2 = dot(projected, projected)
            assert (35*m)**2 <= v2 <= (60*m)**2
            w.append(2 * Q(min(d+1,n-d), m*m)**2 * v2)
        total += sum(w)
        out.append(w[0])
        for d in range(1,m):
            out.extend([(w[d]+w[-d])/2]*2)
    assert len(out) == m*m*n and min(out)>0 and sum(out)==total
    assert max(out) <= 7200
    assert 1600*m**3 < total <= 7200*m**3
    remaining = total
    for t, lam in enumerate(sorted(out, reverse=True), 1):
        remaining -= lam
        if 100*remaining <= total:
            break
    assert 7200*100*t >= 99*total
    print("weights", m, "exact", len(out), "10% for mixed output alone", t)


def samples():
    """Exact Gram and affine-orthogonality tests on 48 samples.
    n=3. Use integer cos and sin coordinates 2 cos, 2/sqrt(3) sin.
    """
    cos, sin = (2,-1,-1), (0,1,-1)
    def phase(d, r):
        return cos[d*r%3], sin[d*r%3]
    basis, linear = [], []
    for a,b,c,d,r in product((-1,1),(-1,1),(-1,1),(-1,1),range(3)):
        eps, eta = (a,b),(c,d)
        row = [1,c,d] + [int(r==j) for j in range(3)]
        for x, t in product(eps,range(3)):
            row.extend(x*q for q in phase(t,r))
        linear.append(row)
        basis.append([x*y*q for x,y in product(eps,eta) for q in (1,*phase(1,r))])
    X = list(zip(*basis))
    assert len(set(map(tuple,linear)))==48
    for i,x in enumerate(X):
        assert all(dot(x,y)==0 for y in zip(*linear))
        for j,y in enumerate(X):
            assert dot(x,y)==(48*(3,6,2)[i%3]//3 if i==j else 0)
    print("Gram",len(linear),"observations",len(X),"independent features")


def finite_convolution():
    """Complex calculation independent of the support count, including pressure."""
    J, m = 7, 7
    K, n = 6 << J, 2*m-1
    rho = K**(-1/3)
    D = setup(J,m)
    r = 4
    phase = lambda t: exp(2j*pi*t*r/n)
    eps = lambda i: (-1)**(i*(i+1)//2)
    eta = lambda j: (-1)**(j+1)
    cases = []
    for hard in (False,True):
        U = {}
        for k,(bank,axis,i,t,s) in D.items():
            if bank in "pqr":
                a = i**(-1/3) * (-.25j if bank=="r" else 1)
            elif bank in "PQ":
                a = rho/sqrt(m*n+m)*(eps(i)*phase(t) if bank=="P" else eta(i))
            else:
                a = rho/m*phase(t)*(eps(i) if bank=="A" else eta(i) if hard else 1)
            U[k] = (axis, a if s==1 else a.conjugate())
        nu = 1/sum(dot(k,k)*abs(a)**2 for k,(_,a) in U.items())
        raw = defaultdict(lambda:[0j,0j,0j])
        for p,(axis,a) in U.items():
            for q,(col,b) in U.items():
                if q[axis]:
                    k = add(p,q)
                    if max(map(abs,k))<=K or k in U:
                        raw[k][col] += 1j*q[axis]*a*b
        Y, work = {}, {}
        for k in raw.keys()|U.keys():
            v = raw[k]
            pressure = 1j*dot(v,k)/dot(k,k)
            y = [x+1j*pressure*z for x,z in zip(v,k)]
            assert abs(dot(y,k)) < 1e-8
            if k in U:
                col, a = U[k]
                work[k] = (a.conjugate()*y[col]).real
                y[col] += nu*dot(k,k)*a
            if max(map(abs,k))<=K:
                Y[k] = y
        for i,j,d in product(range(m),range(m),range(n)):
            k = (5*(10*m+j),5*(3*m+i),10*m+5*d)
            v = (k[1],k[0],0)
            z = 1j*(rho/m)**2*min(d+1,n-d)*eps(i)*(eta(j) if hard else 1)*phase(d)
            for a,b,c in zip(Y[k],v,k):
                assert abs(a-z*(b-c*dot(v,k)/dot(k,k)))<1e-10
        cases.append((Y,work,nu))
    (L,F,v),(H,G,w)=cases
    assert v==w and F==G and L.keys()==H.keys()
    for k in L:
        for a,b in product(range(3),repeat=2):
            assert abs(L[k][a]*L[k][b].conjugate()-H[k][a]*H[k][b].conjugate())<1e-9
    assert sum(abs(a-b)**2 for k in L for a,b in zip(L[k],H[k])) > 0
    print("floating convolution", K, "matched acceleration tensors", len(H))


if __name__ == "__main__":
    for J in (7,8):
        support(J, (6<<J)//100)
    for m in (1,2,5,7,15):
        weights(m)
    samples()
    finite_convolution()
