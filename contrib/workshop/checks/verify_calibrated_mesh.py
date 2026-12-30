# SPDX-License-Identifier: MIT
"""Exact finite checks for noisy mesh schedules.

Each line combination is built by local one-hop messages. The independent
comparison computes ordinary products from the original input tables.
All statistical tests use integer coefficients or rational moments.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, prod
from random import Random


if not __debug__:
    raise SystemExit("Run without -O to enable the checks.")


def eye(n):
    return [tuple(int(i == j) for j in range(n)) for i in range(n)]


def classical(b):
    e = eye(b*b)
    return [(e[a*b+d], e[d*b+f], e[a*b+f]) for a,d,f in product(range(b), repeat=3)]


STRASSEN = [
    ((1,0,0,1),   (1,0,0,1),  (1,0,0,1)),
    ((0,0,1,1),   (1,0,0,0),  (0,0,1,-1)),
    ((1,0,0,0),   (0,1,0,-1), (0,1,0,1)),
    ((0,0,0,1),   (-1,0,1,0), (1,0,1,0)),
    ((1,1,0,0),   (0,0,0,1),  (-1,1,0,0)),
    ((-1,0,1,0),  (1,1,0,0),  (0,0,0,1)),
    ((0,1,0,-1),  (0,0,1,1),  (1,0,0,0)),
]


def tensor_square(scheme):
    def kron(a, b):
        return tuple(a[2*i+j] * b[2*h+k] for i,h,j,k in product(range(2),repeat=4))
    return [tuple(kron(x,y) for x,y in zip(a,b)) for a,b in product(scheme, repeat=2)]


def check_energy(b, scheme):
    """Build all trilinear coefficients. Post-gain basis equals XY output basis."""
    total = Counter()
    fresh = 0
    for x,y,z in scheme:
        fresh += prod(sum(t*t for t in a) for a in (x,y,z))
        for i,j,k in product(range(b*b),repeat=3):
            total[i,j,k] += x[i]*y[j]*z[k]
    expected = Counter((i*b+k,k*b+j,i*b+j) for i,k,j in product(range(b),repeat=3))
    assert all(total[idx] == expected[idx] for idx in total)
    persistent = sum(v*v for v in total.values())
    assert persistent == b**3
    return F(fresh,persistent)


def axis_step(site, axis, sign):
    return tuple(x + (sign if a == axis else 0) for a, x in enumerate(site))


def run_mesh(p, b, scheme, trace, persistent, repetitions=1, n=None):
    """Clocked local simulation. Assignment i,k,j is always the site address."""
    side = n or p*b
    assert side <= p*b and b*b <= 4*p
    rng = Random(137 + p + b + side + repetitions)
    entries = [[[rng.randint(-3,3) for _ in range(side)] for _ in range(side)]
               for _ in range(3 if trace else 2)]
    locs = list(product(range(p), repeat=3))
    uses = Counter()
    events = Counter()
    base = {}
    sources = [2,0,1] if trace else [2,0]
    enlarged = scheme * repetitions
    r = len(enlarged)
    for site in locs:
        i,k,j = site
        for leg, axis in enumerate(sources):
            a,c = ((i,k),(k,j),(j,i))[leg]
            original = {}
            for h in range(site[axis], b*b, p):
                row, col = divmod(h,b)
                u, v = b*a+row, b*c+col
                if u < side and v < side:
                    # h_t(C)=tr(W_t C), hence transpose the local coefficient index.
                    key = (h if leg != 2 else col*b+row)
                    original[key] = entries[leg][u][v]
                    uses[leg,u,v] += 1
            assert len(original) <= 4
            base[site,axis] = original
    assert len(uses) == side**2 * len(sources) and set(uses.values()) == {1}

    accum = Counter()
    out = Counter()
    received = {}
    site_gain = {site:rng.randint(-2,3) for site in locs}
    direct = Counter()
    gains = {}
    for tick in range(5*(p-1)+r):
        sent = {}

        def send(axis, sign, tag, value):
            dst = axis_step(site,axis,sign)
            assert 0 <= dst[axis] < p
            key = dst,axis,sign
            assert key not in sent, "directed edge over capacity"
            sent[key] = (tag,value)

        def get(axis, sign, expected):
            tag,value = received.pop((site,axis,sign))
            assert tag == expected
            return value

        for site in locs:
            i,k,j = site
            e = tick-(p-1)-sum(site)
            args = []
            for leg,axis in enumerate(sources):
                x = site[axis]
                d = sum(site)-x
                t = tick-d-(p-1)+x
                if 0 <= t < r:
                    value = 0 if x == p-1 else get(axis,-1,t)
                    coeff = enlarged[t][leg]
                    value += sum(coeff[h]*a for h,a in base[site,axis].items())
                    if x > 0:
                        send(axis,-1,t,value)
                if 0 <= e < r:
                    if x > 0:
                        value = get(axis,1,e)
                    else:
                        assert t == e
                    args.append(value)
                    if x < p-1:
                        send(axis,1,e,value)

            if 0 <= e < r:
                assert len(args) == len(sources)
                events[site,e] += 1
                gain = site_gain[site] if persistent else rng.randint(-2,3)
                gains[site,e] = gain
                value = prod(args) * gain
                if trace:
                    accum[site] += value
                else:
                    if k > 0:
                        value += get(1,1,e)
                    if k < p-1:
                        send(1,1,e,value)
            if not trace:
                t = tick-3*(p-1)-i-j+k
                if 0 <= t < r:
                    if k < p-1:
                        value = get(1,-1,t)
                    else:
                        assert t == e
                    if k > 0:
                        send(1,-1,t,value)
                    for h in range(k,b*b,p):
                        a,f = divmod(h,b)
                        u, v = b*i+a, b*j+f
                        if u < side and v < side:
                            out[u,v] += value * enlarged[t][2][h]
        assert not received
        received = sent

    assert not received
    assert len(events) == p**3*r and set(events.values()) == {1}
    if trace:
        # 3(p-1) additional one-hop steps. In each axis phase senders
        # at the same coordinate are pairwise disjoint.
        for axis in range(3):
            for x in reversed(range(1,p)):
                for site in locs:
                    if site[axis] == x:
                        accum[axis_step(site, axis, -1)] += accum.pop(site,0)
        out[0,0] = accum[0,0,0]

    # Direct reference on the input arrays. Persistent gains factor out
    # of a whole block. Fresh gains are checked only for the classical
    # monomials, whose index order is (a,d,f).
    if not persistent:
        assert scheme == classical(b)
    for u,v,w in product(range(side), repeat=3):
        site = u//b, v//b, w//b
        if persistent:
            gain = repetitions * site_gain[site]
        else:
            term = ((u%b)*b + v%b)*b + w%b
            gain = sum(gains[site,term+h*b**3] for h in range(repetitions))
        value = gain * entries[0][u][v] * entries[1][v][w]
        if trace:
            direct[0,0] += value * entries[2][w][u]
        else:
            direct[u,w] += value
    assert direct == out
    return len(events)


def test_schedules():
    count = events = 0
    for trace in (False, True):
        for p,b,reps,n in ((1,1,1,1),(2,2,2,3),(4,2,1,8),(8,2,1,16),(4,3,1,11)):
            events += run_mesh(p,b,classical(b),trace,False,reps,n)
            count += 1
        for p,b,scheme in ((7,2,STRASSEN),(4,2,STRASSEN),(2,2,STRASSEN)):
            events += run_mesh(p,b,scheme,trace,True)
            count += 1
    return count, events

def test_latin():
    checks = 0
    for n in range(1,46):
        for den in (8,9,16,32,77,155,1000):
            beta = F(1,den)
            q = min(n,den//4)
            sizes = [n//q + (x < n%q) for x in range(q)]
            blocks = [(i,(i+j)%q,j) for i,j in product(range(q),repeat=2)]
            for axis in range(3):
                assert len({x[:axis]+x[axis+1:] for x in blocks}) == q*q
            f = F(sum(prod(sizes[x] for x in triple) for triple in blocks), n**3)
            assert f >= 2*beta
            for v in (F(1,3),F(7),F(1301)):
                reps = ceil(v*beta/(f-beta))
                assert f*reps / (reps+v) >= beta
                checks += 1
    return checks


def test_group_bound():
    checks = 0
    rng = Random(97)
    for _ in range(240):
        n = rng.randint(1,9)
        groups = rng.randint(1,n)
        label = {(i,j):rng.randrange(groups) for i,j in product(range(n),repeat=2)}
        h = rng.randint(1,n**3)
        v = F(rng.randint(1,11),rng.randint(1,4))
        total = 0
        maxw = F(0)
        for k in range(groups):
            out = {x for x in label if label[x] == k}
            ax = {(i,j) for i,j in label if rng.randrange(2)}
            by = {(i,j) for i,j in label if rng.randrange(2)}
            ell = n*len(out)
            g = sum((i,j) in ax and (j,t) in by for i,t in out for j in range(n))
            assert g*g <= len(ax)*len(by)*len(out)
            if not ell:
                continue
            w = h*g/(h+v*g)
            assert v*w**3 <= h*(1-w/ell)*len(ax)*len(by)*len(out)
            total += len(out)
            maxw += w
            checks += 1
        assert total == n**2
        beta = maxw/n**3
        # Each X,Y entry can occur in at most groups cubes in this toy instance.
        assert v*beta**3 * n**3 <= groups**2*h*(1-beta)
    return checks


def test_repetition():
    checks = 0
    for m in range(1,35):
        for rho in (1,3,8,240,10**3,10**7):
            p = 1
            while p**4 < rho*m**3:
                p += 1
            if p <= m:
                b = ceil(F(m,p))
                assert b*b <= 4*p and rho*b**3 <= 8*p
            else:
                q = ceil(F(p,m))
                assert p <= m*q < 2*p
                assert ceil(F(rho,q**3)) <= p+1
            checks += 1
    return checks


def test_gain_phase():
    checks = 0
    for g in range(2,42):
        for r in range(1,g//2+1):
            for shift in range(g):
                assert any((shift+s)//g == (shift+s+r-1)//g for s in (0,g//2))
                checks += 1
    return checks


if __name__ == "__main__":
    assert check_energy(3,classical(3)) == 1
    assert check_energy(2,STRASSEN) == 4
    assert check_energy(4,tensor_square(STRASSEN)) == 16
    print("fresh / persistent variance ratios", 1,4,16)
    print("clocked schedules and local gain events", test_schedules())
    print("Latin-square accuracy checks", test_latin())
    print("distributed-output inequalities", test_group_bound())
    print("replica volumes and clock lengths", test_repetition())
    print("absolute gain phase checks", test_gain_phase())
