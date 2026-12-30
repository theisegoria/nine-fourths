# SPDX-License-Identifier: MIT
"""Exact finite controls for HIDDEN_UPDATE.md. Standard library only."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil

if not __debug__:
    raise SystemExit("Run without -O so assertions are active.")

R, Z = F(15, 16), F(1, 256)
SIGNS = (-1, 1)
FRACTION = F(246017, 247234)


def arm(sigma):
    for a, b, s in product(SIGNS, SIGNS, (F(1), Z)):
        e = a*b
        chi = 1 if s == 1 else -1
        f = sigma*chi*e
        c = s*(a+R*b)
        assert c and c == s*a*(1+sigma*R*chi*f)
        yield a, b, s, e, f, c


def masks():
    # Units of pi/12. The three centers each have four translates.
    centers = sorted(6*j + t for j in range(4) for t in (0, 3, 4))
    assert min(b-a for a, b in zip(centers, centers[1:]+[24])) == 1
    assert F(42, 1000) < F(1, 12) and 4*F(21, 1000) < F(1, 2)
    # Exact DFT at fourth roots of unity. H2's center contributes
    # an extra minus sign at m=4.
    for m in range(-12, 13):
        w = (2, 3, 2, 1)  # integer numerators with common denominator 8
        t = sum((-1j)**((m*j) % 4) for j in range(4))
        u = sum(v*(-1j)**((m*j) % 4) for j, v in enumerate(w))
        assert t == (4 if m % 4 == 0 else 0)
        assert u == (8, -2j, 0, 2j)[m % 4]
    assert (-1j)**2 == -1
    assert 2*48+1 < 128 < 3*45-1
    for parity in (0, 1):
        assert [i for i in range(-2, 3) if (i-parity) % 4 == 0] == [parity]
        assert set((parity-1, parity+1)) <= set(range(-2, 3)) - {parity}
        waves = [(1, 0), (-1, 0), (parity, 1), (-parity, -1)]
        sums = {(u[0]+v[0], u[1]+v[1]) for u, v in product(waves, repeat=2)}
        assert not sums.intersection(waves)  # no quadratic frequency match
    assert 1+F(48**2, 24**2+9**2) < 5
    assert (F(10, 16)+2+8*F(257, 2))/4 < 258
    assert 64**2 == 16**3 and 258*16 < 2**14
    print("PASS comb supports, exact DFT, retained modes, shell budget")


def labels():
    def observations(sigma):
        out = [Counter() for _ in range(6)]
        for a, b, s, e, f, c in arm(sigma):
            # Suppress geometry and uniform phases. U active energy
            # involves the two diagonal terms and the cross term -2 R E.
            indices = ((s, a, f), (s, b, f), (s, a, b),
                       (a, b, f, c/s),
                       (s, e, c*c/s, s*s*e, R*R*s*s),
                       (s, a, f, c*c/s))
            for cnt, v in zip(out, indices):
                cnt[v] += 1
        return out

    left, right = map(observations, SIGNS)
    assert left[:5] == right[:5]
    assert not (left[5] & right[5])  # conditional powers distinguish
    for sigma in SIGNS:
        raw = list(arm(sigma))
        assert len({(a, f, s) for a, b, s, e, f, c in raw}) == 8
        assert sum(c for a, b, s, e, f, c in raw) == 0
        for f0, s0 in product(SIGNS, (F(1), Z)):
            assert sum(c for a, b, s, e, f, c in raw if (f, s) == (f0, s0)) == 0
    print("PASS resolved, pair-sign, path and work marginals with negative joint control")


def oriented_blocks(n):
    for i, j, l in product(range(n), repeat=3):
        p = (45*n+3*i, 24*n+3*j, 9*n+3*l)
        for perm, signs in product(permutations(range(3)), product(SIGNS, repeat=3)):
            # Re=e_j in the chosen orientation.
            axis = perm.index(0)
            if signs[axis] == 1:
                yield tuple(s*p[q] for q, s in zip(perm, signs)), axis


def geometry(n):
    m = 24*n**3
    act, high, cutoff = set(), set(), Counter()
    for p, j in oriented_blocks(n):
        def pair(wave):
            return max(wave, tuple(-u for u in wave))

        k = tuple(q + n*(j == h) for h, q in enumerate(p))
        assert max(map(abs, p)) % 3 == 0 and max(map(abs, k)) % 3 == n % 3 != 0
        act.add(pair(p))
        high.add(pair(k))
        cutoff[4*p[j]] += 1
    assert len(act) == len(high) == m and not act & high
    assert cutoff == {180*n+12*i: m//n for i in range(n)}
    # At a fixed block, compare the revealed labels just before
    # and at its cutoff. Suppress phases and sign of the representative.
    for q in (128*n-1, *[180*n + 12*i + h for i in range(n) for h in (-1, 0)]):
        freq = Counter()
        for index, count in cutoff.items():
            measures = []
            for sigma in SIGNS:
                dist = Counter()
                for a, b, s, e, f, c in arm(sigma):
                    u4 = abs(a-R*b) if q >= index else None
                    dist[s, a, f, u4] += 1
                    assert 1-R*e == abs(a-R*b)
                    assert sigma == e*f*(1 if s == 1 else -1)
                measures.append(dist)
            freq[q] += count*(8 - sum((measures[0] & measures[1]).values()))
        assert F(freq[q], 8*m) == F(min(n, max(0, (q-180*n)//12+1)), n)
    return m


def phase(t):
    return F(1-t*t, 1+t*t), F(2*t, 1+t*t)


def products():
    cases = 0
    for sigma in SIGNS:
        exact = approximate = total = 0
        for a, b, s, e, f, c in arm(sigma):
            total += c*c/s
            if f == 1:
                exact += c*c/s
            pred = s*a*(1+R) if f == 1 else 0
            approximate += (c-pred)**2/s
            for eps, j in product(SIGNS, range(-9, 10)):
                x, y = phase(j)
                # Multiply imaginary parts explicitly in both orientations.
                u = (-eps*s*a*y, s*a*x)
                v = (eps*x, y)
                d = u[1]*v[0] - u[0]*v[1]
                chi = (2*d*d-1-Z*Z)/(1-Z*Z)
                assert d == eps*s*a
                assert d + sigma*R*f*(d*chi) == eps*c
                cases += 1
        assert exact/total == (FRACTION if sigma == 1 else 1-FRACTION)
        if sigma == 1:
            assert approximate/total == F(2117, 247234) < F(1, 100)
        else:
            assert approximate/total > F(1, 4)
    assert F(31, 16) < 3 and F(31, 320) < F(1, 10)
    print("PASS signed decoder, discarded small-scale correction and lag", cases)


def widths():
    tests = 0
    f = FRACTION
    for j, eta, sigma in product(range(40), (F(1, 10), F(3, 20), F(1, 4)), SIGNS):
        m = 24*8**j
        q = 1-eta**2
        a = f if sigma == 1 else 1-f
        p = sorted(((a/12, 12), ((1-a)/(2*m), 2*m)), reverse=True)
        assert sum(t*k for t, k in p) == 1
        first, second = p
        def captured(d):
            return first[0]*min(d, first[1]) + second[0]*max(d-first[1], 0)

        lo, hi = 0, 12+2*m
        while lo < hi:
            mid = (lo+hi)//2
            if captured(mid) >= q:
                hi = mid
            else:
                lo = mid+1
        assert captured(lo-1) < q <= captured(lo)
        if sigma == 1:
            assert lo == 12
        else:
            assert (m >= 6*f/(1-f)) == (j >= 2)
            assert lo == (ceil(2*m*q/f) if j < 2 else 12+ceil(2*m*(1-eta**2/f)))
            assert lo > 3*m//2
        tests += 1
    print("PASS sorted spectral integer thresholds", tests)


def harmonics():
    # Direct Laurent expansion using Gaussian integers (small exact pairs).
    angles = [a+1j*b for a, b in product(range(-2, 3), repeat=2)]
    equality = count = 0
    for u, v, w in product(angles, repeat=3):
        p = {0: 1}
        for factor in (u, v, w):
            q = Counter()
            for k, c in p.items():
                q[k+1] += c*factor
                q[k-1] += c*factor.conjugate()
            p = q
        assert p[1] == p[-1].conjugate() and p[3] == p[-3].conjugate()
        a = (p[1]*p[-1]).real
        b = (p[3]*p[-3]).real
        assert 0 <= a <= 9*b
        equality += (0 < a == 9*b)
        count += 1
    assert 0 < equality < count
    assert 1-F(119, 120)*FRACTION == F(392057, 29668080) > F(1, 100)
    assert 1-F(129, 120)*FRACTION < F(1, 100)
    print("PASS first versus third harmonics, including equality", count, equality)


def minimax():
    # Direct loss of the projection of Y_t with trace x on the carrier,
    # using independent enumeration of the two labels at common input.
    records = {}
    for sigma in SIGNS:
        for a, b, s, e, f, c in arm(sigma):
            records.setdefault((a, s, f), {})[sigma] = c

    den = sum(w[1]**2/s for (a, s, f), w in records.items())
    assert den == sum(w[-1]**2/s for (a, s, f), w in records.items())
    assert R*R/(1+R*R) == F(225, 481)
    lam = (1-Z)/(1+Z)
    def power(t):
        return (1+2*lam*R*t+R*R*t*t)/(2*(1+R*R))

    def risk(t, k, h, sigma):
        acc = 0
        for (a, s, f), w in records.items():
            label = w[sigma]
            mix = ((1+t)*w[1]+(1-t)*w[-1])/2
            frac = k if f == 1 else h
            acc += (frac*(label-mix)**2 + (1-frac)*label**2)/s
        return acc/den

    count = 0
    for j in (2, 3, 12, 25):
        m = 24*8**j
        for d in (1, 11, 12, 13, 12+m//100, m, 2*m+11, 2*m+12):
            x = min(12, d)
            k, h = F(x, 12), F(d-x, 2*m)
            t = -min(F(1), lam*(k-h)/(R*(k+h)))
            assert -1 <= t <= 0
            assert power(t)/12 >= power(-t)/(2*m)
            worst = 1-k*power(t)-h*power(-t)
            losses = [risk(t, k, h, sig) for sig in SIGNS]
            assert worst == max(losses)
            assert t == -1 or losses[0] == losses[1]
            if d == 2*m+12:
                assert t == 0 and losses[0] == F(225, 481)
            count += 1

    # For M=24 and M=192, find rational priors bracketing the eigenvalue
    # tie, and check that the active derivative can straddle zero there.
    for m in (24, 192):
        l, u = -F(1), F(0)
        def diff(t):
            return power(t)/12 - power(-t)/(2*m)
        assert diff(l) < 0 < diff(u)
        for _ in range(60):
            t = (l+u)/2
            if diff(t) > 0:
                u = t
            else:
                l = t
        assert diff(l) <= 0 <= diff(u)
        assert lam+R*l > 0 and -lam+R*u < 0
    print("PASS common predictors, sorted and tied regimes", count)


if __name__ == "__main__":
    masks()
    labels()
    products()
    widths()
    harmonics()
    minimax()
    print("PASS disjoint oriented blocks and exact TV steps", sum(geometry(n) for n in (1, 2, 4, 8)))
