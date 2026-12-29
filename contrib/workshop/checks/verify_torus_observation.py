"""Exact checks for TORUS_OBSERVATION.md, run from the Workshop root."""
from sympy import I, Matrix, Rational, diag, eye, zeros

from verify_torus_multiplicity import TARGET, coords, field, matrices, norm


def reconstruction():
    basis = eye(15).columnspace()
    k = Matrix.hstack(*(coords(matrices(v)[1]) for v in basis))
    solve = k.inv()
    values = [field(v) for v in basis]

    def derivative(x):
        fx = field(x)
        return Matrix.hstack(*(field(x+v)-fx-y for v, y in zip(basis, values)))

    slices = [derivative(v) for v in basis]
    bound = max(sum(abs(c) for m in slices for c in m[i, :]) for i in range(15))
    assert bound == 160 and norm(solve) == Rational(7, 8)
    m = derivative(solve*TARGET)
    assert m.det() == Rational(-41542551203970449593035915264, 1953125)
    inv = m.inv()
    assert inv*m == eye(15) and norm(inv) < 4
    assert 4*bound*norm(solve)*Rational(1, 1120) <= Rational(1, 2)
    x = Matrix([1, -2, 1, 2, 1, -2, 1, 0, -2, 0, -1, 2, -1, 0, 1])
    assert field(x) == TARGET
    # Acceleration from direct commutators, independent of the Jacobian assembly.
    h, z = matrices(x)
    dh, dz = matrices(solve*TARGET)
    assert coords(dz) == TARGET
    acceleration = coords((-I*(dz*h+z*dh-dh*z-h*dz)).expand())
    assert inv*acceleration == x
    assert inv*(-acceleration) == -x
    # A nonsingular linear solve alone cannot validate observations.
    assert field(inv*zeros(15, 1)) != TARGET
    print("Exact reconstruction, inconsistent pair and uniform bound passed")


def adaptive_shells():
    from sympy import conjugate, expand, sqrt

    def skew(g, c):
        return (I*(c*g+conjugate(c)*g.H)).expand()

    def flat(x):
        return x.expand().reshape(n*n, 1)

    def comm(x, y):
        return (x*y-y*x).expand()

    for n, q in [(2, -1), (3, (-1+I*sqrt(3))/2)]:
        u = diag(*(expand(q**j) for j in range(n)))
        v = eye(n)[:, list(range(1, n))+[0]]
        a = skew(u, 1+2*I)+skew(v, 3+5*I)
        b = skew(u*v, 7+11*I)+skew(u*v.H, 13+17*I)
        modes = [(j, k) for j in range(n) for k in range(n) if j or k]
        basis = [(u**j*v**k).expand() for j, k in modes]
        coords = Matrix.hstack(*(flat(x) for x in basis))
        velocities = []
        for first in (a, (u*a*u.H).expand()):
            velocities.append(flat(comm(first, b)))
            for sign in (1, -1):
                response = Matrix.hstack(*[
                    flat(comm(first, x) if j*k else comm(x, sign*b))
                    for (j, k), x in zip(modes, basis)])
                assert response.rank() == n*n-2
                blind = coords*response.nullspace()[0]
                assert Matrix.hstack(blind, flat(first-sign*b)).rank() == 1
            assert comm(3*first, b) == comm(first, 3*b)
            # At the bad nonzero baseline, swapping the two shell
            # multipliers preserves both velocities.
            assert comm(2*first, 3*b) == comm(3*first, 2*b)
            assert comm(3*first, 4*b) == comm(4*first, 3*b)
        assert Matrix.hstack(*velocities).rank() == 2
    print("Two-shell adaptive probes and fixed collisions at N=2,3 passed")


def active_recovery():
    from sympy import sqrt

    for n, q, weights in [(3, (-1+I*sqrt(3))/2, (0, 3, 3)),
                          (3, (-1+I*sqrt(3))/2, (0, 1, 1)),
                          (4, I, (0, 2, 4, 2)), (4, I, (0, 1, 4, 1))]:
        u = diag(*[(q**j).expand() for j in range(n)])
        v = eye(n)[:, list(range(1, n))+[0]]
        modes = [(a, b) for a in range(n) for b in range(n) if a or b]
        basis = [(u**a*v**b).expand() for a, b in modes]
        eigen = [weights[a]+weights[b] for a, b in modes]
        # Parameterize by stream coordinates. Assemble the response from
        # matrix commutators, without assuming the predicted blind modes.
        rows = []
        for g, lam in [(u, weights[1]), (u*v, 2*weights[1]),
                       (u**2*v, weights[2]+weights[1]), (v, weights[1])]:
            h = (I*((2+I)*g+(2-I)*g.H)).expand()
            assert h.H == -h and h.trace() == 0
            rows.append(Matrix.hstack(*[
                ((s-lam)*(h*x-x*h)).expand().reshape(n*n, 1)
                for x, s in zip(basis, eigen)]))
        pair = Matrix.vstack(*rows[:2])
        exceptional = n == 4 and weights[1] == 2
        assert pair.rank() == n*n-1-int(exceptional)
        if exceptional:
            assert pair[:, modes.index((2, 0))] == zeros(2*n*n, 1)
        chosen = Matrix.vstack(rows[0], rows[2 if exceptional else 1])
        assert chosen.rank() == n*n-1
        if n == 4:
            assert rows[-1][:, modes.index((2, 0))] != zeros(n*n, 1)
        # Solve from direct differences of the quadratic field.
        p = (I*(u+u.H+v+v.H)+v-v.H).expand()
        w = weights[1]*p
        if n == 4:
            p += I*u**2
            w += I*weights[2]*u**2
        def velocity(stream, state):
            return (stream*state-state*stream).expand()

        rhs = []
        for g, lam in [(u, weights[1]), (u**2*v, 6) if exceptional
                       else (u*v, 2*weights[1])]:
            h = (I*((2+I)*g+(2-I)*g.H)).expand()
            rhs.append((velocity(p+h, w+lam*h)-velocity(p, w)).reshape(n*n, 1))
        coeff = chosen.gauss_jordan_solve(Matrix.vstack(*rhs))[0]
        assert (sum((a*x for a, x in zip(coeff, basis)), zeros(n))-p).expand() == zeros(n)

        if n == 4:
            # Recover the U² coefficient with a nuisance V² component.
            p = I*(3*u**2+v**2+u+u.H)
            w = I*(weights[2]*(3*u**2+v**2)+weights[1]*(u+u.H))
            h = I*((2+I)*v+(2-I)*v.H)
            diff = velocity(p+h, w+weights[1]*h)-velocity(p, w)
            f = Matrix(n, n, lambda j, k: Rational(1, 2)*I**(j*k))
            delta, eig = (f.H*diff*f).expand(), (f.H*h*f).expand()
            off = Matrix(n, n, lambda j, k: 0 if j == k else
                         delta[j, k]/(eig[j, j]-eig[k, k]))
            raw = (u**2*f*off*f.H).trace().expand()/n
            assert raw/(1-Rational(weights[1], weights[2])) == 3*I*weights[2]
    print("Active Weyl recovery and exceptional kernel at N=3,4 passed")


def collision():
    # N = 4, d = 2. The central shift U^2 commutes with both generators.
    u = diag(1, I, -1, -I)
    v = eye(4)[:, [1, 2, 3, 0]]
    j = u**2
    assert j.trace() == 0 and j != zeros(4)
    assert j*v**2 == v**2*j
    x = u+u.H+v**2
    for centred in (False, True):
        def lap(h):
            if centred:
                return 3*h-sum((g*h*g.H+g.H*h*g-g**2*h*(g.H)**2/2
                                for g in (u, v)), zeros(4))
            return 4*h-sum((g*h*g.H+g.H*h*g for g in (u, v)), zeros(4))

        def velocity(h):
            return (lap(h)*h-h*lap(h)).expand()

        assert lap(j) == 4*j
        assert velocity(x) != zeros(4)
        for t in (-2, 1, 3):
            assert velocity(x+t*j) == velocity(x)
    print("Nonstationary central shifts passed for both symbols")


def hidden_circle():
    # N=6, q^2 is a primitive cube root. Use the actual clock basis.
    from sympy import sqrt
    n = 6
    q = (1+I*sqrt(3))/2
    u = diag(*[(q**j).expand() for j in range(n)])
    v = eye(n)[:, list(range(1, n))+[0]]
    a, b = (u**3).expand(), v**3
    assert a*b == -b*a and a*a == b*b == eye(n)
    e, g = (u**2).expand(), v**2
    x, y = (e+e.H).expand(), (e*g+(e*g).H).expand()
    rot = (3*eye(n)+4*b*a)/5
    z = (-7*a+24*b)/25
    assert rot*rot.H == eye(n) and rot*a*rot.H == z
    assert all((p*h-h*p).expand().is_zero_matrix for p in (a, b) for h in (e, g))

    for centred in (False, True):
        # First row of the circulant by inverse DFT of the symbol.
        weights = (0, 1, 4, 9, 4, 1) if centred else (0, 1, 3, 4, 3, 1)
        kernel = [sum(weights[j]*q**((j*k) % n) for j in range(n)).expand()/n
                  for k in range(n)]

        def lap(h):
            return sum((kernel[k]*s**k*h*(s.H)**k for k in range(n)
                        for s in (u, v)), zeros(n)).expand()

        assert lap(x) == weights[2]*x and lap(y) == (2*weights[2]*y).expand()
        assert lap(a) == weights[3]*a and lap(b) == weights[3]*b
        # A rotation transporting the histories need not preserve the field.
        steady = I*(u+u.H)
        moved = (rot*steady*rot.H).expand()
        assert lap(steady) == steady
        # The new sidebands (m +/- 1,m) have a common weight.
        axial = -7*steady/25
        side = (moved-axial).expand()
        weight = weights[2]+weights[3]
        assert lap(side) == (weight*side).expand()
        stream = axial+side/weight
        assert lap(stream) == moved
        assert (stream*moved-moved*stream).expand() != zeros(n)
        data = []
        for hidden in (a, z):
            stream = I*(x+y+hidden)
            state = lap(stream)
            velocity = (stream*state-state*stream).expand()
            assert velocity != zeros(n)
            data.append((state, velocity, (stream*state).trace().expand()))
        assert data[0][1:] == data[1][1:]
        assert data[0][0] != data[1][0]
        assert (rot*data[0][0]*rot.H-data[1][0]).expand().is_zero_matrix
        # Seven evaluations determine a degree-six polynomial.
        for t in range(7):
            def at(state):
                return (t*eye(n)-state).det(method="berkowitz")
            assert (at(data[0][0])-at(data[1][0])).expand() == 0

    for m in range(2, 33):
        sign = diag(*[(-1)**j for j in range(2*m)])
        shift = eye(2*m)[:, list(range(m, 2*m))+list(range(m))]
        assert sign*shift == (-1)**m*shift*sign
    print("Isospectral circle at N=6 for both symbols and parity through N=64 passed")


def symmetry_count():
    # Enumerate generator images preserving the clock relation. Phases
    # are exponents modulo n. Test the stabilizer of the moving part.
    from itertools import product
    axes = ((1, 0), (-1, 0), (0, 1), (0, -1))
    for n in range(5, 33):
        m = n//2
        count, stabilizer = 0, []
        for (a, b), (c, d) in product(axes, repeat=2):
            if (a*d-b*c-1) % n:
                continue
            for j, k in product(range(n), repeat=2):
                count += 1
                if n % 4 != 2:
                    continue
                # X fixes the first axis and its squared generator phase.
                if b or (2*j) % n:
                    continue
                # Y=U^2 V^2 + q^(-4) U^(-2) V^(-2).
                if (2*(j+k)+(4 if a == -1 else 0)) % n == 0:
                    stabilizer.append(((j*m) % n, (k*m) % n))
        assert count == 4*n*n
        if n % 4 == 2:
            assert len(stabilizer) == 8
            assert set(stabilizer) == set(product((0, m), repeat=2))
    print("Generator counts and moving-part stabilizers through N=32 passed")


def hidden_three():
    from math import gcd
    from sympy import sqrt, symbols

    # Both possible primitive clock phases on the three-dimensional block.
    t, x, y, z, w = symbols("t x y z w", real=True)
    b = eye(3)[:, [1, 2, 0]]
    for sign in (1, -1):
        omega = (-1+sign*I*sqrt(3))/2
        a = diag(1, omega, (omega**2).expand())
        assert (a*b-omega*b*a).expand().is_zero_matrix
        h = (x+I*y)*a+(z+I*w)*b
        h = (h+h.H).expand()
        cubic = x**3-3*x*y**2+z**3-3*z*w**2
        expected = t**3-3*(x*x+y*y+z*z+w*w)*t-2*cubic
        assert ((t*eye(3)-h).det()-expected).expand() == 0
        # A transverse direction on the unit sphere at the zero level.
        assert cubic.subs({x: 0, z: 0}) == 0
        assert cubic.diff(x).subs({x: 0, y: 1}) == -3

    # Full clock indices, grouped by residue mod m. Repeated blocks
    # differ by a cyclic reordering. Check moving and hidden labels.
    for m in range(4, 41):
        n = 3*m
        for residue in range(m):
            labels = [(residue+j*m) % 3 for j in range(3)]
            assert (len(set(labels)) == 3) == (gcd(m, 3) == 1)
        if m % 3 == 0:
            continue
        assert 9 % n != 0 and (6 % n, 3) not in (
            (0, 3), (0, n-3), (-6 % n, n-3))
        assert {(3*i % n, 3*j % n) for i in range(m) for j in range(m)} & {
            (m, 0), (2*m, 0), (0, m), (0, 2*m)} == set()

    # At N=9 the hidden generators commute. Equal cubic data alone
    # no longer guarantee equality of spectra.
    a = diag(1, (-1+I*sqrt(3))/2, (-1-I*sqrt(3))/2)
    from sympy import kronecker_product
    h = I*(a-a.H)
    p, q = kronecker_product(h, eye(3)), kronecker_product(eye(3), h)
    assert (p**4).trace().expand() != (((3*p+4*q)/5)**4).trace().expand()
    print("Order-three symbolic spectra, index checks and N=9 failure passed")


def hidden_factors():
    """Trace walks for all primitive twists, plus direct clock determinants."""
    from collections import defaultdict
    from math import gcd
    from sympy import Poly, cyclotomic_poly, symbols

    q, t = symbols("q t")
    for d in range(3, 17):
        # Key records counts of A,A*,B,B* and the phase exponent.
        paths = {(0, 0, 0, 0, 0): 1}
        for length in range(1, d+1):
            nxt = defaultdict(int)
            for (a, b, c, e, phase), count in paths.items():
                nxt[a+1, b, c, e, (phase-c+e) % d] += count
                nxt[a, b+1, c, e, (phase+c-e) % d] += count
                nxt[a, b, c+1, e, phase] += count
                nxt[a, b, c, e+1, phase] += count
            paths = nxt
            for (a, b, c, e, phase), count in paths.items():
                if (a-b) % d or (c-e) % d or (a == b and c == e):
                    continue
                assert length == d and max(a, b, c, e) == d
                assert count == 1 and phase == 0
            if length == 4:
                assert paths[2, 2, 0, 0, 0] == paths[0, 0, 2, 2, 0] == 6
                assert paths[1, 1, 1, 1, 0] == 16
                assert paths[1, 1, 1, 1, 1] == paths[1, 1, 1, 1, d-1] == 4

    # a=1,b=-1 and a=i,b=-i give the same phase sum for odd d.
    # For a different phase sum use a=b=1. Compare over Q[q]/Phi_d.
    for d in (5, 7):
        phi = Poly(cyclotomic_poly(d, q), q)
        def char(a, b):
            h = diag(*[a*q**j+a.conjugate()*q**((-j) % d) for j in range(d)])
            v = eye(d)[:, list(range(1, d))+[0]]
            return (h+b*v+b.conjugate()*v.T).charpoly(t).all_coeffs()

        base = char(Rational(1), -Rational(1))
        for a, b, delta in ((I, -I, 0), (Rational(1), Rational(1), -4)):
            diff = [Poly((x-y).expand(), q, extension=I).rem(
                phi.set_domain("QQ_I")).as_expr() for x, y in zip(char(a, b), base)]
            assert diff == [0]*d+[delta]

    for factors in ((5, 7), (5, 7, 11), (2, 3, 5, 7), (4, 9, 5)):
        n = 1
        for d in factors:
            n *= d
        assert len({tuple(j % d for d in factors) for j in range(n)}) == n
        for d in factors:
            assert gcd(n//d, d) == 1
            for e in factors:
                if d != e:
                    assert (n//d)*(n//e) % n == 0
    print("Trace walks through 16, exact d=5,7 determinants and four CRT splits passed")


def central_blocks():
    # X = V^d + V^-d + D, D has the same diagonal list on each block.
    # Choose D with one spike in each block, consecutive in the clock basis.
    for d, m in ((2, 2), (3, 3), (4, 2), (5, 5), (8, 2), (9, 3)):
        n = d*m
        v = eye(n)[:, list(range(1, n))+[0]]
        x = diag(*[m*int(j < d)-1 for j in range(n)])+v**d+(v.T)**d
        indices = [list(range(j, n, d)) for j in range(d)]
        assert all(x.extract(g, g) == x.extract(indices[0], indices[0]) for g in indices)
        # The two DFT sums must be nonzero at frequency one.
        from sympy import Poly, cyclotomic_poly, symbols
        q = symbols("q")
        phi = Poly(cyclotomic_poly(n, q), q)
        assert not Poly(sum(q**i for i in range(d)), q).rem(phi).is_zero
        assert not Poly(1-q**d, q).rem(phi).is_zero
        # Cyclically shift the distinguished block.
        states = []
        for j in range(d):
            h = diag(*[d*int(i % d == j)-1 for i in range(n)])
            assert h*x == x*h and h.trace() == 0
            states.append(x+h)
        assert all(z.charpoly() == states[0].charpoly() for z in states)
        # The diagonal spike interval has one reflection and no
        # nontrivial translations. Its reflection reverses block labels.
        fixed = [(s, k) for s in (1, -1) for k in range(n)
                 if {(s*j+k) % n for j in range(d)} == set(range(d))]
        assert fixed == [(1, 0), (-1, d-1)]
        assert len({min(j, d-1-j) for j in range(d)}) == (d+1)//2
        if d >= 3:
            # Distinct cyclic shifts of a non-reflection-symmetric pattern.
            pattern = tuple(2*i-d+1 for i in range(d))
            rotations = {pattern[j:]+pattern[:j] for j in range(d)}
            assert len(rotations) == d and pattern[::-1] not in rotations
            assert len({tuple(sum(p[i]*p[(i+k) % d] for i in range(d))
                              for k in range(d)) for p in rotations}) == 1
    print("Central block spectra and orbit counts passed")


def digit_shifts():
    """Independently rotate periodic digits and check the entire short families."""
    from itertools import product
    from math import prod

    def correlations(c):
        size = len(c)
        return tuple(sum(c[i]*c[(i+k) % size] for i in range(size)) for k in range(size))

    for radices in ((2, 2), (2, 2, 2), (2, 2, 2, 2), (3, 3), (3, 3, 3),
                    (2, 3), (3, 2), (2, 2, 3), (5, 5)):
        periods = [prod(radices[:i+1]) for i in range(len(radices))]
        d = periods[-1]
        places = [1]+periods[:-1]
        ramp = tuple(2*j-d+1 for j in range(d))


        expected = correlations(ramp)
        family = set()
        for shifts in product(*(range(period) for period in periods)):
            c = tuple(2*sum(place*((j+t)//place % radix)
                            for place, radix, t in zip(places, radices, shifts))-d+1
                      for j in range(d))
            assert tuple(sorted(c)) == ramp and correlations(c) == expected
            family.add(c)
        count = prod(periods)
        assert len(family) == count
        orbits = {min(c, c[::-1]) for c in family}
        assert len(orbits) == (count//2 if max(radices) == 2 else count)

    # An arbitrary permutation can change autocorrelation.
    assert correlations((0, 1, 2, 3)) != correlations((0, 2, 1, 3))
    print("Nine exhaustive digit-shift families passed")


def cycle_energy():
    from collections import Counter
    from itertools import permutations
    from math import factorial

    def score(c):
        total = first = second = 0
        for v in c:
            total += v
            first += total
            second += total*total
        assert total == 0
        return len(c)*second-first*first

    for d in range(3, 11):
        ramp = tuple(2*i-d+1 for i in range(d))
        counts = Counter()
        # Pin the minimum to remove rotations, then account for reversal.
        for tail in permutations(ramp[1:]):
            if tail[0] < tail[-1]:
                counts[score((ramp[0],)+tail)] += d
        assert sum(counts.values()) == factorial(d)//2
        mean = Rational(d*d*(d+1)*(d*d-1), 36)
        assert sum(k*v for k, v in counts.items()) == mean*sum(counts.values())
        assert len({k % 4 for k in counts}) == 1
        assert max(counts.values())*(mean+2) >= sum(counts.values())
        assert max(counts.values()) == (3, 4, 10, 42, 140, 496, 3780, 11970)[d-3]
        if d == 10:
            assert counts[2161] == 11970

        # Direct inverse on the constant-orthogonal subspace.
        shift = eye(d)[:, list(range(1, d))+[0]]
        inv = (2*eye(d)-shift-shift.T+Matrix.ones(d)/d).inv()
        for c in (ramp, ramp[::2]+ramp[1::2]):
            assert d*(Matrix(c).T*inv*Matrix(c))[0] == score(c)

    d = 16
    denom = d*d*(d+1)*(d*d-1)+72
    assert (36*factorial(d)+denom-1)//denom == 678679689
    print("Cycle inverse, score means and exhaustive multiplicities through d=10 passed")


def centred_energy():
    from math import lcm
    from sympy import Poly, cyclotomic_poly, primerange, symbols

    x = symbols("x")
    for d in (*primerange(3, 32), 6):
        phi = Poly(cyclotomic_poly(d, x), x)
        scale = lcm(*range(1, d//2+1))**2
        weights = [Poly(sum((scale//min(j, d-j)**2)*x**((i*j) % d)
                            for j in range(1, d)), x).rem(phi) for i in range(d)]
        if d != 6:
            # Pair opposite lags. Test independence over Q after reduction.
            columns = [[w.nth(k) for k in range(phi.degree())]
                       for w in weights[1:d//2+1]]
            assert Matrix(columns).rank() == d//2
        else:
            six = [w.as_expr() for w in weights]
            assert six == [94, 23, -41, -58, -41, 23]

    def prefix_score(row):
        from itertools import accumulate
        s = list(accumulate(v-3 for v in row))
        return 7*sum(v*v for v in s)-sum(s)**2

    first, second = (0, 1, 2, 3, 5, 6, 4), (0, 1, 2, 3, 6, 5, 4)
    assert prefix_score(first) == prefix_score(second)
    assert [sum(x*y for x, y in zip(c, c[1:]+c[:1])) for c in (first, second)] == [77, 76]

    def scores(values):
        c = Matrix(values)-Matrix.ones(6, 1)*Rational(sum(values), 6)
        corr = [sum(c[i]*c[(i+k) % 6] for i in range(6)) for k in range(6)]
        centred = sum(h*w for h, w in zip(corr, six))
        v = eye(6)[:, [1, 2, 3, 4, 5, 0]]
        cycle = (c.T*(2*eye(6)-v-v.T+Matrix.ones(6)/6).inv()*c)[0]
        return centred, cycle, corr

    for a, b, same in (((1, 2, 17, 0, 64, 0), (2, 1, 17, 0, 64, 0), 0),
                       ((0, 1, 2, 3, 4, 5), (0, 1, 2, 5, 3, 4), 1)):
        p, q = scores(a), scores(b)
        assert sorted(a) == sorted(b) and p[2] != q[2]
        assert p[same] == q[same] and p[1-same] != q[1-same]
        if same == 0:
            assert p[:2] == (303610, Rational(4948, 3)) and q[1] == Rational(3303, 2)
        else:
            assert p[:2] == (2844, Rational(329, 24)) and q[0] == 2818
    print("Centred prime ranks through 31 and opposite six-block collisions passed")


def sixth_order():
    from math import gcd

    for h in range(2, 129):
        units = [j for j in range(h) if gcd(j, h) == 1]
        pairs = {(r+s) % h for r in units for s in units}
        assert pairs == {2*j % h for j in range(h)}
        assert pairs | {(j+1) % h for j in pairs} == set(range(h))

    a, b = (-1, 0, 1), (-4, -3, -2, 1, 8)
    c, z = (tuple((-1)**j*(sign*a[j % 3]+b[j % 5]) for j in range(30))
            for sign in (1, -1))
    assert sorted(c) == sorted(z) and sum(c) == 0
    assert all(z != x[t:]+x[:t] for x in (c, c[::-1]) for t in range(30))

    def inner(x, y, order):
        return sum(sum(x[j]*y[(j+t) % 30] for j in range(30))**order
                   for t in range(30))

    for k in range(2, 7):
        distance = inner(c, c, k)+inner(z, z, k)-2*inner(c, z, k)
        assert distance == (0 if k < 6 else 147416785920000)
    assert sum(c[j]**5*c[(j+1) % 30]-z[j]**5*z[(j+1) % 30]
               for j in range(30)) == 16560
    print("Order-five collision and sixth-order separation at 30 blocks passed")


def higher_correlations():
    from itertools import permutations, product
    from math import prod

    def statistic(x, *lags):
        return sum(v*prod(x[(j+k) % len(x)] for k in lags)
                   for j, v in enumerate(x))

    def pairs(x):
        return tuple(statistic(x, k) for k in range(len(x)))

    def anchored(x):
        j = x.index(1)
        return x[j:]+x[:j]

    for b in range(2, 33):
        first = tuple(2**j for j in range(2*b))
        second = tuple(v for j in reversed(range(b)) for v in first[2*j:2*j+2])
        c, z = (x+tuple(-v for v in x) for x in (first, second))
        assert sorted(c) == sorted(z) and pairs(c) == pairs(z)
        assert anchored(z) not in (c, anchored(c[::-1]))
        if b == 2:
            assert [statistic(x, 0, 0, 1) for x in (c, z)] == [68, 1988]

    c = (1, 2, 4, 8, -1, -2, -4, -8)
    target = pairs(c)
    classes = {(1,)+p for p in permutations(c[1:]) if pairs((1,)+p) == target}
    assert len(classes) == 4
    fourth = set()
    for x in classes:
        assert anchored(x[::-1]) in classes and anchored(x[::-1]) != x
        assert all(statistic(x, *t) == 0 for t in product(range(8), repeat=2))
        fourth.add(tuple(statistic(x, *t) for t in product(range(8), repeat=3)))
    assert len(fourth) == 4
    print("Four fourth-order classes at eight blocks and 31 pair reversals passed")


def reduction_support():
    from math import gcd
    from sympy import isprime, primerange

    for d in range(7, 513):
        if d in (9, 21) or (d >= 100 and isprime(d)):
            continue
        primes = primerange(3, 38 if d < 100 else d//2+1)
        q = next(p for p in primes if d < 4*p and 2*p < d and d % p)
        n = d//2
        reduced = [Rational(q*q, j*j) for j in range(1, n+1)]
        assert all(v.q % q for v in reduced)
        assert [j for j, v in enumerate(reduced, 1) if v.p % q] == [q]
        units = {j for j in range(1, n+1) if gcd(j, d) == 1}
        assert {min(q*j % d, -q*j % d) for j in units} == units
        if not isprime(d):
            assert n-len(units) >= 2
    print("Prime selection and reduced support through 512 passed")


def recover_correlations(d, matrix, energy):
    """Decode differences from direct Fourier and inverse-cycle scores."""
    n = d//2
    count = max(0, n-1-matrix.rows//2)
    if not count:
        return
    # The integer kernel acts as -2d K^+ on zero-sum vectors.
    a = Matrix(d, d, lambda i, j: ((i-j) % d)*((j-i) % d))
    row = eye(d)[0, :]
    system = matrix
    for _ in range(count):
        row = row*a
        system = system.col_join(Matrix([[row[j+1]-row[j] for j in range(1, n)]]))
    if d == 21:
        assert system[[0, 1, 2, 3, 4, 10, 12, 13, 14], :].det() % 1009 == 868
    if d == 6:
        assert system[[0, 2], :].det() % 1009 == 13

    # Independent samples from the actual cycle inverse and Fourier powers.
    lap = Matrix(d, d, lambda i, j: 2 if i == j else
                 -1 if (i-j) % d in (1, d-1) else 0)
    inv = (lap + Matrix.ones(d)/d).inv() - Matrix.ones(d)/d

    def measure(c):
        total = energy(c)
        scores = [-total.nth(j)/2 for j in range(matrix.rows)]
        y = c
        for k in range(1, count+1):
            y = inv*y
            scores.append((-2*d)**k*c.dot(y)/2)
        return Matrix(scores)

    c = Matrix([2*i-d+1 for i in range(d)])
    other = Matrix(list(c)[::2]+list(c)[1::2])
    rhs = measure(c)-measure(other)
    t = system.gauss_jordan_solve(rhs)[0]
    assert system*t == rhs and not t.free_symbols
    assert len(system[:-1, :].nullspace()) == 1
    decoded = zeros(d, 1)
    for j, v in enumerate(t, 1):
        for sign in (-1, 1):
            decoded[sign*(j+1) % d] += v
            decoded[sign*j % d] -= v
    for k in range(d):
        assert decoded[k] == sum(c[i]*c[(i+k) % d]-other[i]*other[(i+k) % d]
                                 for i in range(d))


def centred_classification():
    from math import lcm
    from sympy import Poly, cyclotomic_poly, isprime, symbols

    x = symbols("x")
    witnesses = joint_witnesses = 0
    for d in (*range(3, 41), 49):
        n = d//2
        phi = Poly(cyclotomic_poly(d, x), x)
        scale = lcm(*range(1, n+1))**2
        powers = [Poly(x**k, x).rem(phi) for k in range(d)]
        weights = [sum((scale//min(j, d-j)**2)*powers[i*j % d]
                       for j in range(1, d)) for i in range(n+1)]
        # A swap of 1 and 0 yields successive differences in the
        # symmetric lag basis, counting a self-opposite lag just once.
        matrix = Matrix([[weights[i].nth(k)-weights[i+1].nth(k)
                          for i in range(1, n)] for k in range(phi.degree())])
        if d == 4:
            assert matrix[0, 0] == 6
        if d == 9:
            assert matrix[[0, 1, 4], :].det() == 6475707
        kernel = matrix.nullspace()
        assert len(kernel) == max(0, n-1-phi.degree()//2)
        assert (not kernel) == (isprime(d) or d in (4, 9))
        joint = matrix.col_join(Matrix([[d-2*j-1 for j in range(1, n)]]))
        minors = {6: ([0, 2], 13), 8: ([0, 1, 4], 150),
                  25: ([0, 1, 2, 6, 7, 8, 9, 10, 11, 12, 20], 760)}
        if d in minors:
            rows, residue = minors[d]
            assert joint[rows, :].det() % 1009 == residue
        joint_kernel = joint.nullspace()
        assert len(joint_kernel) == max(0, n-2-phi.degree()//2)
        if d == 21:
            assert joint[[0, 1, 2, 3, 4, 10, 12], :7].det() % 1009 == 935
        if d == 49:
            assert (len(kernel), len(joint_kernel)) == (2, 1)
            # A nonzero 22-column minor over a finite field certifies
            # the lower rank bound independently of rational elimination.
            from sympy import GF
            assert joint.to_DM().convert_to(GF(1009)).rank() == 22
        assert (not joint_kernel) == (isprime(d) or d in (4, 6, 8, 9, 25))
        if not kernel:
            continue

        c = [1, 0]+list(kernel[0])+[0]*(d-n-1)
        other = [0, 1]+c[2:]

        def correlation(row, k):
            return sum(row[j]*row[(j+k) % d] for j in range(d))

        delta = [correlation(c, k)-correlation(other, k) for k in range(d)]
        assert any(delta) and sum(delta) == delta[0] == 0

        # Independent energy evaluation by multiplying the Laurent sums.
        def energy(row):
            total = Poly(0, x)
            for r in range(1, d):
                pos = sum(v*powers[(r*j) % d] for j, v in enumerate(row))
                neg = sum(v*powers[(-r*j) % d] for j, v in enumerate(row))
                total += (scale//min(r, d-r)**2)*pos*neg
            return total.rem(phi)
        recover_correlations(d, matrix, energy)
        assert energy(c) == energy(other)
        witnesses += 1
        if not joint_kernel:
            continue

        # Independently evaluate the cycle form by centred prefix sums.
        def cycle(row):
            from itertools import accumulate
            mean = Rational(sum(row), d)
            s = list(accumulate(v-mean for v in row))
            return d*sum(v*v for v in s)-sum(s)**2

        coeffs = list(joint_kernel[0])
        if d == 10:
            assert [207872*v for v in coeffs] == [141551, -23774, -359953, 207872]
        c = [1, 0]+coeffs+[0]*(d-n-1)
        other = [0, 1]+c[2:]
        assert any(correlation(c, k) != correlation(other, k) for k in range(d))
        assert cycle(c) == cycle(other) and energy(c) == energy(other)
        joint_witnesses += 1
    assert joint_witnesses == 23 and witnesses == 26
    print("Inverse cycle reconstruction and last-row deletion passed")
    print("Joint recovery through 40 and at 49 passed with", joint_witnesses, "swaps")
    print("Centred classification through 40 and at 49 passed with", witnesses, "swaps")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    reconstruction()
    adaptive_shells()
    active_recovery()
    collision()
    hidden_circle()
    symmetry_count()
    hidden_three()
    hidden_factors()
    central_blocks()
    digit_shifts()
    cycle_energy()
    centred_energy()
    higher_correlations()
    sixth_order()
    reduction_support()
    centred_classification()
