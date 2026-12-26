"""Exact regressions for docs/TRIANGLE_STABILITY.md. Python 3.10+."""
from itertools import product
from fractions import Fraction as Q


def check_identities(n):
    # Free abelian exponents for all 3 n² edge symbols.
    def edge(t, i, j):
        return 1 << (8 * (t*n*n + i*n + j))

    def d(i, j, k):
        return edge(0, i, j) + edge(1, j, k) + edge(2, k, i)

    # Each signed coefficient has absolute value below 256, so the least
    # nonzero base-256 digit cannot be cancelled by any higher terms.
    for o in range(n):
        def u(i):
            return -edge(2, o, i)

        def v(j):
            return edge(1, j, o)

        def w(k):
            return edge(2, k, o) + u(o)

        for i, s, j, t, k, r in product(range(n), repeat=6):
            residual = (d(i, s, o) + d(o, j, t) - d(o, j, o)
                        + d(r, o, k) + d(o, o, o) - d(r, o, o) - d(o, o, k))
            gram = u(i) + v(j) + w(k) - u(r) - v(s) - w(t)
            direct = edge(0, i, s) + edge(1, j, t) + edge(2, k, r)
            assert direct == gram + residual
            if (i, j, k) == (r, s, t):
                assert residual == d(i, j, k)
    return n**7


def mul(a, b):
    x, y = a
    r, s = b
    return x*r-y*s, x*s+y*r


def power(q, k):
    if k < 0:
        return power((q[0], -q[1]), -k)
    result = (1, 0)
    for _ in range(k):
        result = mul(result, q)
    return result


def conjugate(z):
    return z[0], -z[1]


def times(a, b, c):
    return mul(mul(a, b), c)


def check_extremizer(m, beta):
    # beta is the rational unit point (cos beta, sin beta).
    re, im = Q(m*m-1, m*m+1), Q(2*m, m*m+1)
    assert re**2 + im**2 == beta[0]**2 + beta[1]**2 == 1
    c7, s7 = power((re, im), 7)
    assert c7 >= beta[0]  # 7 theta <= beta for the chosen points
    one = (1, 0)
    gram = {}
    leakage = []
    for sigma, tau, w0, w1 in product((-1, 1), repeat=4):
        q = (re, sigma*im)
        u = [(tau*beta[0], -tau*sigma*beta[1]), one]
        v = [one, (tau, 0)]
        w = [(w0, 0), (w1, 0)]
        a, b, c = {}, {}, {}
        for i, j in product(range(2), repeat=2):
            a[i, j] = times(power(q, 1-2*i-2*j+4*i*j), u[i], conjugate(v[j]))
            b[i, j] = times(power(q, -2*j+4*i*j), v[i], conjugate(w[j]))
            c[i, j] = times(power(q, 4*i*j), w[i], conjugate(u[j]))
        for i, j, k in product(range(2), repeat=3):
            observed = times(a[i, j], b[j, k], c[k, i])
            assert observed == power(q, (1, -1, 1, 7)[i+j+k])
        # Reconstruct using only the observed edges, including at the anchor.
        r = [conjugate(c[0, i]) for i in range(2)]
        s = [b[j, 0] for j in range(2)]
        t = [mul(c[k, 0], r[0]) for k in range(2)]
        for recovered, original in zip((r, s, t), (u, v, w)):
            assert recovered == [mul(z, conjugate(w[0])) for z in original]
        joint = [times(*p) for p in product(r, s, t)]
        for i, j in product(range(8), repeat=2):
            gram.setdefault((i, j), []).append(mul(joint[i], conjugate(joint[j])))
        leakage.append(times(a[0, 0], b[1, 1], c[1, 1]))
    for (i, j), values in gram.items():
        x, y = map(sum, zip(*values))
        assert y == 0
        if i == j:
            assert x == 16
        else:
            assert abs(x) <= 16*beta[0]
    assert tuple(map(sum, zip(*leakage))) == (16*(c7*beta[0]+s7*beta[1]), 0)
    assert c7 == 64*re**7 - 112*re**5 + 56*re**3 - 7*re
    assert (1-c7) <= 49*(1-re)
    return (1-c7)/(1-re)


def check_budget(n):
    """Evaluate targeted hidden triples directly, then find binary row ranks."""
    triples = list(product(range(n), repeat=3))
    bits = {}
    for i, j, k in triples:
        bits[i, j, k] = ((1 << (i*n+j)) | (1 << (n*n+j*n+k))
                         | (1 << (2*n*n+k*n+i)))

    def rank(rows):
        basis = {}
        for row in rows:
            while row:
                pivot = row.bit_length()
                if pivot not in basis:
                    basis[pivot] = row
                    break
                row ^= basis[pivot]
        return len(basis)

    threshold = n**3 - (n-1)**3
    assert rank(bits.values()) == threshold
    assert rank(row for p, row in bits.items() if 0 in p) == threshold
    if n == 2:
        passing = [mask for mask in range(256)
                   if rank(row for i, row in enumerate(bits.values())
                           if mask & (1 << i)) == threshold]
        assert min(mask.bit_count() for mask in passing) == 7
        assert len(passing) == 9
        # Uniform subsets detect each of the eight singleton violations
        # equally often, at every budget, including 0 and 8.
        for m in range(9):
            subsets = [mask for mask in range(256) if mask.bit_count() == m]
            for location in range(8):
                hits = sum(bool(mask & (1 << location)) for mask in subsets)
                assert 8*hits == m*len(subsets)

    q = (Q(399, 401), Q(40, 401))
    assert power(q, 7)[0] < q[0]
    for target in triples:
        a, b, c = {}, {}, {}
        for i, j in product(range(n), repeat=2):
            x, y, z = i == target[0], j == target[1], j == target[2]
            a[i, j] = power(q, 1-2*x-2*y+4*x*y)
            b[i, j] = power(q, -2*z+4*(i == target[1])*z)
            c[i, j] = power(q, 4*(i == target[2])*(j == target[0]))
        for i, j, k in triples:
            value = times(a[i, j], b[j, k], c[k, i])
            assert value[0] == (power(q, 7)[0] if (i, j, k) == target else q[0])

    # An independent vertex sign survives exactly on unmatched entries.
    for i, s, j, t, k, r in product(range(n), repeat=6):
        mask = ((1 << i) ^ (1 << r) ^ (1 << (n+s)) ^ (1 << (n+j))
                ^ (1 << (2*n+t)) ^ (1 << (2*n+k)))
        assert (mask == 0) == (i == r and s == j and t == k)
    return len(triples)


def check_fresh_samples():
    q = (Q(12, 13), Q(5, 13))
    d, e = 1-q[0], 1-power(q, 7)[0]
    assert e == Q(121066009, 62748517)
    triples = list(product(range(2), repeat=3))
    for eps in (Q(1, 16), Q(1, 1000)):
        for gap in (eps, eps/7):
            b = eps/4
            a, rho = (eps-b*e)/d, gap/(e-d)
            null = [1-a-b, a, b]
            alt = [1-a-b, a-rho, b+rho]
            for p, r in ((null, alt), (alt, null)):
                assert min(p) > 0 and sum(p) == 1
                chi = sum((x-y)**2/y for x, y in zip(p, r))
                assert chi <= 20*gap**2/eps
            for target in triples:
                for location in triples:
                    law = {}
                    for u in (q, conjugate(q)):
                        x, y, z = (i == j for i, j in zip(location, target))
                        phase = times(power(u, 1-2*x-2*y+4*x*y),
                                      power(u, -2*z+4*y*z), power(u, 4*z*x))
                        for atom, mass in [((1, 0), null[0]), (u, a-rho),
                                           (power(u, 7), b), (phase, rho)]:
                            law[atom] = law.get(atom, 0)+mass/2
                    p = alt if location == target else null
                    assert len(law) == 5 and law[1, 0] == p[0]
                    for k, mass in [(1, p[1]), (7, p[2])]:
                        assert law[power(q, k)] == law[power(q, -k)] == mass/2
                    assert sum((1-z[0])*m for z, m in law.items()) == eps+gap*(location == target)

            # Three locations sampled 0, 1 and 2 times. Enumerate all
            # transcripts after dropping the independent fair signs.
            ratio = [y/x for x, y in zip(null, alt)]
            divergence = 0
            for i, j, k in product(range(3), repeat=3):
                likelihood = (1+ratio[i]+ratio[j]*ratio[k])/3
                divergence += null[i]*null[j]*null[k]*(likelihood-1)**2
            assert divergence == (chi+(1+chi)**2-1)/9
    print("Fresh samples: 256 exact location laws and four mixture identities")


def check_snapshots():
    from collections import Counter
    from math import comb

    # The eight matched signs are functions of twelve independent edge bits.
    rows = [(1 << (2*i+j)) | (1 << (4+2*j+k)) | (1 << (8+2*k+i))
            for i, j, k in product(range(2), repeat=3)]
    counts = Counter(sum(((x & row).bit_count() % 2) << h
                         for h, row in enumerate(rows)) for x in range(4096))
    assert len(counts) == 128 and set(counts.values()) == {32}
    for mask in range(256):
        span = {0}
        for h, row in enumerate(rows):
            if mask & (1 << h):
                span |= {x ^ row for x in span}
        exposed = [h for h, row in enumerate(rows) if row in span]
        assert len(exposed)**2 <= mask.bit_count()**3
        # Group by actual observed answers and test conditional cancellation.
        fibres = {}
        for x in counts:
            fibres.setdefault(x & mask, []).append(x)
        for h in range(8):
            for fibre in fibres.values():
                bias = sum(1-2*((x >> h) & 1) for x in fibre)
                assert abs(bias) == (len(fibre) if h in exposed else 0)

    eps, lam = Q(1, 16), Q(1, 2)
    kappa = eps*lam**2
    for h, g in product(range(8), repeat=2):
        def sign(x, i):
            return 1-2*((x >> i) & 1)

        moment = sum(m*(1-lam*sign(x, h))*(1-lam*sign(x, g))
                     for x, m in counts.items())/4096
        assert 1-eps+eps*moment == 1+kappa*(g == h)
        deficit = sum(m*(1-lam*sign(x, h))*(1-sign(x, g))
                      for x, m in counts.items())/4096
        assert deficit == 1+lam*(g == h)

    for gamma in (Q(1, 5), Q(1, 2), Q(1)):
        for ticks in range(12):
            avg = sum(comb(ticks, r)*gamma**r*(1-gamma)**(ticks-r)
                      *((1+kappa)**(r+1)-1)/8 for r in range(ticks+1))
            assert avg == ((1+kappa)*(1+gamma*kappa)**ticks-1)/8
    print("Shared snapshots: 256 read sets, 64 tilt pairs, 36 refresh mixtures")


def check_dependence():
    from collections import Counter
    # Nonreversible random refresh of a three-cycle with uniform invariant law.
    # Enumerate paths and compare a separated pair of block votes with
    # composition of the event kernel and transition powers.
    states = range(3)
    p = [[Q(1, 6)+Q((i+1) % 3 == j, 2) for j in states] for i in states]
    assert p[0][1] != p[1][0] and all(sum(col) == 1 for col in zip(*p))

    def matmul(a, b):
        return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]

    def path_mass(path):
        mass = Q(1, 3)
        for i, j in zip(path, path[1:]):
            mass *= p[i][j]
        return mass

    # A block event is two successive zero states.
    event = [[p[i][j] if i == j == 0 else Q(0) for j in states] for i in states]
    gap = p
    for k in range(1, 6):
        joint = matmul(matmul(event, gap), event)
        exact = sum(path_mass((0, 0, *middle, 0, 0))
                    for middle in product(states, repeat=k-1))
        assert sum(map(sum, joint))/3 == exact
        gap = matmul(gap, p)

    # Finite analogue over a prime field. Every two distinct ticks in
    # one period give a bijection, yet a whole run can stay in one arc.
    prime = 31
    paths = [tuple((u+t*v) % prime for t in range(8))
             for u, v in product(range(prime), repeat=2)]
    for t in range(8):
        for s in range(t):
            assert len(Counter((path[s], path[t]) for path in paths)) == prime**2
    for length in range(1, 9):
        for u, v in product(range(prime), repeat=2):
            if prime <= 4*u < 2*prime and 4*length*v < prime:
                assert all(prime <= 4*z < 3*prime for z in paths[u*prime+v][:length])
    print("Dependence: five kernel products, 28 pair bijections, eight run lengths")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print("Entry identities", sum(check_identities(n) for n in range(1, 6)))
    ratios = []
    for m in (10, 20, 100, 1000, 10000):
        ratios.append(check_extremizer(m, (0, 1)))
        check_extremizer(m, (Q(3, 5), Q(4, 5)) if m >= 20 else (Q(17, 145), Q(144, 145)))
        check_extremizer(m, power((Q(m*m-1, m*m+1), Q(2*m, m*m+1)), 7))
    assert ratios == sorted(ratios)
    assert Q(489999, 10000) < ratios[-1] < 49
    print("15 exact laws, 16 atoms each, all eight reconstructed joint products")
    print("Hidden targets", sum(check_budget(n) for n in range(2, 7)))
    check_fresh_samples()
    check_snapshots()
    check_dependence()
