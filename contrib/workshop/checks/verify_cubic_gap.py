# SPDX-License-Identifier: MIT
"""Finite certificates for CUBIC_GAP.md. Run with standard Python 3."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import ceil, factorial, prod
from random import Random

if not __debug__:
    raise SystemExit("Run without -O so that verification assertions are active.")


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def plus(a, b):
    return tuple(i + j for i, j in zip(a, b))


def mul(c, a):
    return tuple(c * i for i in a)


def norm(k):
    return max(map(abs, k))


def pair(k):
    return min(k, mul(-1, k))


def rotate(k, perm, signs):
    return tuple(k[i] * s for i, s in zip(perm, signs))


def modes(n, j, l, w):
    p = (42 * n + 3 * j, 24 * n + 3 * l, 9 * n + 3 * w)
    q = plus(p, (n, 0, 0))
    # Remove the scalar n^(-1/3) from the field and the normalizing
    # factor of b from both passive input and output. Only a advects.
    a = plus((1, 0, 0), mul(F(-p[0], dot(p, p)), p))
    a = mul(1 / dot(a, a), a)
    b = (0, p[2], -p[1])
    assert dot(a, q) == n and dot(b, q) == dot(a, p) == dot(b, p) == 0
    assert dot(a, a) <= 5 and dot(a, b) == 0
    assert q[0] >= 43 * n and dot(q, q) >= (43 * n)**2
    inputs = {mul(s, p): (a, (s, 0)) for s in (-2, -1, 1, 2)}
    for t in (-1, 0, 1, 2):
        for sign in (1, -1):
            k = mul(sign, plus(mul(t, p), q))
            inputs[k] = (b, (sign * t, sign))
    assert len(inputs) == 12
    assert all(k != (0, 0, 0) and norm(k) < 256 * n for k in inputs)
    xs, ys = ({norm(k) for k, (c, _) in inputs.items() if c == v} for v in (a, b))
    assert not xs & ys
    assert all(s % 3 == 0 for s in xs) and all(s % 3 != 0 for s in ys)
    assert sorted(norm(k) for k, (_, (_, sign)) in inputs.items() if sign == 1) == [
        n, p[0] + n, 2 * p[0] + n, 3 * p[0] + n
    ]
    result = defaultdict(list)
    for k, (v, sk) in inputs.items():
        for h, (u, sh) in inputs.items():
            factor = dot(v, h)
            if factor:
                out = plus(k, h)
                assert u == b and dot(u, out) == 0
                assert norm(out) < 256 * n
                assert factor == n * sh[1] and sk[1] == 0
                # Weight under (x,y)->(a^2 x,y/a) is +1 for N,
                # hence 0 for every complex modal transfer.
                if out in inputs:
                    assert inputs[out][0] == b
                result[out].append((sk, sh))
    expected = {r: plus(mul(r, p), q) for r in range(-3, 5)}
    assert set(result) == set(expected.values()) | {mul(-1, k) for k in expected.values()}
    assert {r for r, k in expected.items() if k in inputs and norm(k) < 43 * n} == {-1}
    assert expected[-1] == (n, 0, 0)
    assert sorted(result[expected[-1]]) == [((-2, 0), (1, 1)), ((-1, 0), (0, 1))]
    for h in (1, 2):
        active, passive = mul(-h, p), expected[h - 1]
        assert plus(active, passive) == expected[-1]
        assert dot(inputs[active][0], passive) == n
        assert dot(inputs[passive][0], active) == 0
        assert dot(a, inputs[active][0]) / dot(a, a) == 1
        assert dot(b, inputs[passive][0]) / dot(b, b) == 1
    # Nonzero expected transfers under tanh G must involve only the three
    # independent Gaussian variables occurring in G and their conjugates.
    allowed = {(1, 0), (-1, 0), (-1, 1), (1, -1), (0, 1), (0, -1)}
    possible = [
        (r, sk, sh)
        for r, k in expected.items() if (r, 1) in allowed
        for sk, sh in result[k] if {sk, sh} <= allowed
    ]
    assert sorted(possible) == [(-1, (-1, 0), (0, 1)), (0, (1, 0), (-1, 1))]
    return expected, b, {r: result[k] for r, k in expected.items()}


def determinant():
    alpha = [(0, 0), (1, 0), (1, 1), (0, -1)]
    beta = [0, 1, -1, 2]
    poly = Counter()
    for ix in permutations(beta):
        # Permuting beta, whose entries are not sorted. Compute sign in the
        # original column order.
        inv = sum(beta.index(a) > beta.index(b) for i, a in enumerate(ix) for b in ix[i + 1 :])
        keys = tuple(sorted((a - j, b) for (a, b), j in zip(alpha, ix)))
        if (0, 0) not in keys:
            poly[keys] += (-1) ** inv
    assert sum(map(abs, poly.values())) == 14
    return poly


def variances(terms):
    poly = determinant()
    wick, response = [], []
    for r in range(-3, 5):
        c = d = 0
        for pair1, pair2 in product(terms[r], repeat=2):
            keys = pair1 + tuple(mul(-1, k) for k in pair2)
            counts = Counter(keys)
            if all(counts[k] == counts[mul(-1, k)] for k in counts):
                c += prod(factorial(v) for k, v in counts.items() if k > (0, 0))
            d += poly[tuple(sorted(keys))] * prod(factorial(v) for v in counts.values())
        wick.append(c)
        response.append(d)
    assert wick == [1, 2, 2, 3, 3, 2, 2, 1]
    assert response == [0, 0, -2, 0, 0, 2, 0, 0]
    return wick, response


def check_orbits(n):
    seen, freqs = {}, Counter()
    template = None
    low = Counter()
    u_pairs = set()
    v_pairs = set()
    for j, l, w in product(range(n), repeat=3):
        expected, b, terms = modes(n, j, l, w)
        if template is None:
            template = terms
        assert terms == template
        for perm, signs in product(permutations(range(3)), product((-1, 1), repeat=3)):
            if rotate((1, 0, 0), perm, signs) > (0, 0, 0):
                p = plus(expected[0], mul(-1, expected[-1]))
                for h in (1, 2):
                    index = pair(rotate(mul(-h, p), perm, signs))
                    assert all(index) and index not in u_pairs
                    u_pairs.add(index)
                    passive = pair(rotate(expected[h - 1], perm, signs))
                    assert all(passive) and passive not in v_pairs
                    v_pairs.add(passive)
            for r, k in expected.items():
                key = pair(rotate(k, perm, signs))
                if r == -1:
                    low[key] += 1
                    continue
                desc = (j, l, w, r, pair(rotate(b, perm, signs)))
                assert seen.setdefault(key, desc) == desc
                freqs[key] += 1
    assert set(freqs.values()) == {2}
    assert len(seen) == 7 * 24 * n**3
    assert len(low) == 3 and set(low.values()) == {16 * n**3}
    assert not set(low) & set(seen)
    assert not u_pairs & v_pairs and len(u_pairs) == len(v_pairs) == 48 * n**3
    print(f"n={n}, K={256*n-1}, M={24*n**3}, exclusive high pairs={len(seen)}")
    return variances(template)


def check_flux_branch(s):
    pp, qq = (-s, 2 * s, 0), (s, 0, 0)
    u = {pp: (1, F(1, 2), 0), qq: (0, 0, 1j), plus(pp, qq): (0, 0, 1)}
    u.update({mul(-1, k): tuple(c.conjugate() for c in v) for k, v in u.items()})
    out = defaultdict(lambda: (0, 0, 0))
    for (k, v), (h, w) in product(u.items(), repeat=2):
        assert dot(k, v) == 0
        factor = dot(v, h)
        if factor:
            out[plus(k, h)] = plus(out[plus(k, h)], mul(1j * factor, w))
    assert len(out) == 8
    transfers = Counter()
    for k, v in out.items():
        assert dot(k, v) == 0 and abs(v[2]) == s and norm(k) <= 4 * s
        if k in u:
            transfers[norm(k)] += dot(tuple(c.conjugate() for c in u[k]), v).real
    assert transfers == Counter({s: 2 * s, 2 * s: -2 * s})
    assert sum(abs(c)**2 for v in u.values() for c in v) == F(13, 2)
    for k in u:
        if k not in (pp, mul(-1, pp)):
            assert dot(k, k) == norm(k)**2
        assert not all(k)  # cannot hit any terminal probe
    assert len({pair(k) for k in u if dot(k, k) == (2*s)**2}) == 1


def check_common_projection(n):
    axes = [tuple(n * int(i == j) for j in range(3)) for i in range(3)]
    result = Counter()
    for p, q in permutations(axes, 2):
        # The third coordinate direction b below is the passive polarization.
        a = tuple(x // n for x in q)
        b = tuple(int(x == y == 0) for x, y in zip(p, q))
        assert dot(a, p) == dot(b, p) == dot(b, q) == 0
        assert dot(a, q) == n
        for i, j in product((-1, 1), repeat=2):
            k = plus(mul(i, p), mul(j, q))
            assert dot(b, k) == 0 and not all(k) and norm(k) == n
            result[pair(k)] += 1
    assert len(result) == 6 and set(result.values()) == {4}
    assert len(result) * 2 * 2 * 4 + 3 * 2 * 2 * 4 == 144


delta, eta = F(1, 2048), F(1, 2**24)
assert 32 * eta**2 < delta
assert F(1, 2) < F(4, 5)**3
assert F(1, 2**5) < F(3, 4)**9
assert 128**2 < 32**3
assert F(8 * 4 * 3)**3 * (eta / 4)**4 < (delta / 4)**3
assert F(1, 8) + F(1, 4) + F(9, 32) + F(1, 8) == 1 - F(7, 32)
assert 2 * 692 < 40**2
assert 112 + 3 + 10 + F(1, 8) < 1024 - 898
for D in (0, delta / 4):
    for total, center in ((700, F(1, 100)), (8, F(7, 8))):
        for threshold in (center - delta / 10000, center + delta / 10000):
            assert 7 - delta + D < threshold * (total + D)
            assert 7 + 3 * delta / 4 - 3 * delta / 8 > threshold * (total + D)
for n in (1, 2, 4, 8):
    check_common_projection(n)
    c, v = check_orbits(n)
    assert sum(c) * 2 == 32 and sum(v) == 0
    assert c[2] == 2 and v[2] == -2
    assert max(x + delta * y for x, y in zip(c, v)) == 3
    s = 1
    coverage = Counter(range(n, 43 * n))
    while s < n:
        check_flux_branch(s)
        coverage.update(range(s, 2 * s))
        s *= 2
    assert coverage == Counter(range(1, 43 * n))
print("Terminal spectrum, earlier shell transfers, geometric tails and tolerance margins: pass")


# Independently recover the first four odd powers in the signed spherical
# third moments from the increment expansion on two actual Fourier triads.
# Only integer coordinates and the fourth roots of unity occur as inputs.
@lru_cache(None)
def angular(vectors):
    """Exact uniform S^2 average of a product of linear forms."""
    if not vectors:
        return F(1)
    first = vectors[0]
    total = F(0)
    for i, other in enumerate(vectors[1:], start=1):
        remaining = vectors[1:i] + vectors[i + 1 :]
        total += dot(first, other) * angular(remaining)
    return total / (len(vectors) + 1)


def check_angular(pp, qq, a, b):
    # u_P=a, u_Q=i b, u_{P+Q}=b, and real conjugates.
    assert dot(a, pp) == dot(b, pp) == dot(b, qq) == 0
    z = {pp: (1, a), qq: (1j, b), plus(pp, qq): (1, b)}
    z.update({mul(-1, k): (c.conjugate(), v) for k, (c, v) in z.items()})
    transfer = 2 * dot(a, qq) * dot(b, b)
    assert transfer > 0
    for j in range(4):
        m = 2 * j + 1
        mixed = longitudinal = F(0)
        for ks in product(z, repeat=3):
            if plus(plus(*ks[:2]), ks[2]) != (0, 0, 0):
                continue
            # With wave sum zero the increment product reduces to twice i
            # times the sum of three sines.
            phases = 2j * prod(z[k][0] for k in ks)
            vs = tuple(z[k][1] for k in ks)
            assert phases.imag == 0 and phases.real in (-2, 2)
            coeff = F(int(phases.real) * (-1) ** j, factorial(m))
            for k in ks:
                mixed += coeff * dot(*vs[1:]) * angular((vs[0],) + (k,) * m)
                longitudinal += coeff * angular(vs + (k,) * m)
        hot = plus(pp, qq)
        radial = transfer * (dot(qq, qq)**j - dot(hot, hot)**j)
        symbol = F(3 * (-1) ** j, (2 * j + 3) * factorial(2 * j + 1))
        assert mixed == -F(4, 3) * radial * symbol
        assert longitudinal == F(3, 2 * j + 5) * mixed


check_angular((-1, 2, 0), (1, 0, 0), (2, 1, 0), (0, 0, 1))
check_angular((42, 24, 9), (1, 0, 0), (4, -7, 0), (0, 3, -8))
print("Direct angular cubic expansion on both triads through order seven: pass")


# Independent circuit test with direct ordered convolution.
def unit(i):
    return tuple(int(j == i) for j in range(3))


def rot_orbit(v, p, s):
    return tuple(v[i]*t for i,t in zip(p,s))


def vec_add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def scale_vector(c, x):
    return tuple(c*a for a in x)


def positive_pair(k):
    return max(k, scale_vector(-1,k))


def conj(x):
    return tuple(a.conjugate() for a in x)


def conv(u):
    out = {}
    for (p,x),(q,y) in product(u.items(), repeat=2):
        k = vec_add(p,q)
        t = sum(a*b for a,b in zip(x,q))
        if t:
            assert sum(a*b for a,b in zip(k,y)) == 0
            out[k] = vec_add(out.get(k,(0,0,0)),scale_vector(1j*t,y))
    return out


def four_products(a,b):
    ac,bd,bc,ad = a.real*b.real,a.imag*b.imag,a.imag*b.real,a.real*b.imag
    return complex(ac-bd,bc+ad),complex(-ac-bd,ad-bc)


def three_products(x,y):
    a,b,c,d=x.real,x.imag,y.real,y.imag
    ac,bd,ef=a*c,b*d,(a+b)*(c+d)
    return complex(ac-bd,ef-ac-bd)


def common(u,n):
    out={}
    for i,j in combinations(range(3),2):
        m=3-i-j
        p,q=scale_vector(n,unit(i)),scale_vector(n,unit(j))
        x,y=u.get(p,(0,0,0)),u.get(q,(0,0,0))
        a=x[j]+1j*x[m]
        b=y[m]-1j*y[i]
        for sign,c in zip((1,-1),four_products(a,b)):
            k=vec_add(p,scale_vector(sign,q))
            if c:
                out[k]=scale_vector(1j*n*c,unit(m))
                out[scale_vector(-1,k)]=conj(out[k])
    return out


def check_common():
    phases=(1,1j,-1,-1j)
    freq=Counter()
    for i,j in permutations(range(3),2):
        for x,y in product(phases,repeat=2):
            u={unit(i):scale_vector(x,unit(j)),unit(j):scale_vector(y,unit(3-i-j))}
            u.update({scale_vector(-1,k):conj(v) for k,v in u.items()})
            out=common(u,1)
            assert out==conv(u) and len(out)==4
            freq.update(positive_pair(k) for k in out)
    assert len(freq)==6 and set(freq.values())=={64}


def check_terminal(n):
    # Use integer-scaled polarizations to test actual sums of global probes,
    # including the negative orientation and the conjugated branch.
    rng=Random(177+n)
    rotations=list(product(permutations(range(3)),product((-1,1),repeat=3)))
    fwd,defs={},[]
    for i,j,l in product(range(n),repeat=3):
        p=(42*n+3*i,24*n+3*j,9*n+3*l)
        a=(p[1],-p[0],0)  # e1 probe incorporates the advective scale.
        b=(0,p[2],-p[1])
        for perm,sign in rotations:
            c=rot_orbit(unit(0),perm,sign)
            if min(c)<0:
                continue
            jaxis=c.index(1)
            A,B,P=[rot_orbit(v,perm,sign) for v in (a,b,p)]
            nvec=scale_vector(n,c)
            defs.append((P,A,B,nvec))
            for t in (1,2):
                for typ,k in enumerate((scale_vector(-t,P),vec_add(scale_vector(t,P),nvec))):
                    fwd[k]=(jaxis,t,typ,A,B)
    assert len(defs)==24*n**3 and len(fwd)==4*len(defs)
    assert not (set(fwd)&{scale_vector(-1,k) for k in fwd})
    for P,A,B,nvec in defs:
        for neg in (False,True):
            def rand():
                return complex(rng.randrange(1,4),rng.randrange(-3,4))
            u={scale_vector(t,P):scale_vector(rand(),A) for t in (1,2)}
            u.update({vec_add(scale_vector(t,P),nvec):scale_vector(rand(),B) for t in range(4)})
            u.update({scale_vector(-1,k):conj(v) for k,v in u.items()})
            if neg:
                u={k:scale_vector(-1,conj(v)) for k,v in u.items()}
            assert not common(u,n)
            nonzero={k:fwd[k] for k in u if k in fwd}
            assert len(nonzero)==4
            U,V=Counter(),Counter()
            for k,(j,t,typ,aa,bb) in nonzero.items():
                if typ:
                    for m in range(3):
                        V[j,t,m]+=u[k][m]
                else:
                    U[j,t]+=u[k][j]
            out=conv(u)
            for j in range(3):
                k=scale_vector(n,unit(j))
                want=out.get(k,(0,0,0))
                got=tuple(1j*n*sum(three_products(U[j,t],V[j,t,m])
                                  for t in (1,2)) for m in range(3))
                assert got==want


def check_dimension():
    delta,eta=F(1,2048),F(1,2**24)
    assert 3*F(1,4*24)<(1-delta)/12
    assert 7-delta+(1+delta)/12-8*eta**2>7+delta/400
    assert 692>1+delta
    assert 2*(eta/2)**2+delta/400<delta
    for j in range(21):
        n,M=8**j,24*8**(3*j)
        z=2-F(1,128*n)
        count=((128*n-1)**3-(64*n-1)**3)//2
        c=F(1,16*32*n*count)/z
        f=eta/3
        cross=-f/(2*M)
        var=F(1,4*M*(4**j))+c
        improvement=(2*M)*cross**2/var/(4**j)
        assert improvement==2*f**2/(1+4*M*4**j*c)
        assert 0<2*f**2-improvement<2*f**2/F(2**j)
        assert 0<F(4*M,3)*(delta-improvement-delta/400)<2*M



def orbit(k, field):
    values = Counter()
    for p, signs in product(permutations(range(3)), product((-1,1), repeat=3)):
        v = tuple(k[i]*t for i,t in zip(p,signs))
        d = tuple(field[i]*t for i,t in zip(p,signs))
        assert sum(x*y for x,y in zip(v,d)) == 0
        wave = max(v,tuple(-a for a in v))
        values[wave, d.index(1) if 1 in d else d.index(-1)] += 1
    assert len(set(values.values())) == 1
    return set(values)


def outside_orbits(J):
    n = 2**J
    axis, diag, generic = set(),set(),set()
    z = (0,0,1)
    for j in range(J):
        s = 2**j
        axis.update(orbit((s,0,0),z), orbit((0,2*s,0),z))
        diag.update(orbit((2*s,-2*s,0),z))
        generic.update(orbit((-s,4*s,0),z))
    common = orbit((n,n,0),z)
    assert not J or common <= diag
    diag.update(common)
    axis.update(orbit((n,0,0),z))
    assert not ((axis & diag) | (generic & diag) | (generic & axis))
    assert 2*len(axis) == 12*(J+1)
    assert 2*len(diag) == 12*max(J,1)
    assert 2*len(generic) == 24*J


def check_clipped_formula(J):
    n,M = 2**J,24*8**J
    lam = F(3,4*M)
    z = 2-F(1,128*n)
    v = 2*(1024-F(10,13*8)/z)
    f = F(1,2**27)
    assert 12*(f/12)**2/(v/12)==f*f/v
    assert v >= 2*898
    assert 24+48*J+1+F(M,1536) < 2*M
    if J>=15:
        assert n**7*F(1,2**28)**4*16*F(8,3)**3 > 1
    if 1<=J<=14:
        assert n**7 * F(1,2**27)**4 * 32 * F(8,3)**3 < F(23,24)**3
    # Synthetic rational spectrum tests exact clipping against a distinct
    # direct greedy computation after scaling each plateau entry to one.
    count = 24 if J==0 else 12+48*J
    for bias in (F(1,7),F(1),F(5,3)):
        b = F(M,1536)*bias
        weights = [bias*F(j%9+1,4) for j in range(count)]
        clipped=ceil(b+sum(min(1,w) for w in weights))
        need=b+sum(weights)
        purchased=0
        for w in sorted(weights,reverse=True):
            if w<=1:
                break
            need-=w
            purchased+=1
        assert clipped==purchased+ceil(need)
        assert ceil(need)<=2*M



def outside_high_space():
    assert F(31,10)>4*F(7,8)**2
    assert sum((F(1),F(1),F(1,2),F(1,6),F(1,24)))>F(8,3)
    for j in range(25):
        outside_orbits(j)
        check_clipped_formula(j)
    print("PASS J=0..24, multiplicities, V1, exact clipping, onset at J=15")


def main():
    check_common()
    for n in (1,2,4):
        check_terminal(n)
    check_dimension()
    outside_high_space()
    print("PASS 96 common phases, 3504 oriented terminal tests, 21 regression scales")


if __name__=="__main__":
    main()
