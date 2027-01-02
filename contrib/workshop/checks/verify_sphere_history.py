"""Exact coefficient tests for indistinguishable spherical histories."""
from itertools import combinations, product
from math import factorial, gcd, isqrt

from sympy import I, Matrix, Rational, diag, eye, symbols, zeros

from verify_sphere_observation import bracket, ladder


def diagonal_stream(n, width, lap):
    block = eye(width)
    for j in range(width):
        h = zeros(n)
        h[j, j] = 1
        block[:, j] -= lap(h).diagonal().T[:width, :]/((n-1)*n)
    p = zeros(n)
    target = Matrix([(-1)**(i+1) for i in range(width)])
    for j, entry in enumerate(block.inv()*target):
        p[j, j], p[n-1-j, n-1-j] = entry, -entry
    return p


def check(n):
    e, f, z = ladder(n)
    r = n-1
    lam = r*n
    omega = sum(Rational(1, j*(n-j)) for j in range(1, n))-Rational(2, lam)
    assert omega > 0

    def lap(x):
        return (bracket(z, bracket(z, x)) +
                (bracket(e, bracket(f, x))+bracket(f, bracket(e, x)))/2)

    # Coefficients of exp(i omega t) and exp(-i omega t).
    u, v = I*e**r, I*f**r
    metric = eye(n)
    for j in range(1, n):
        metric[j, j] = metric[j-1, j-1]*j*(n-j)
    assert u.H*metric == -metric*v
    assert lap(u) == lam*u and lap(v) == lam*v
    assert lap(z) == 2*z

    def potential(values):
        prefix = 0
        entries = [0]
        for j in range(r):
            prefix += values[j]
            entries.append(entries[-1]-Rational(prefix, (j+1)*(r-j)))
        p = diag(*entries)
        p -= eye(n)*p.trace()/n
        assert lap(p) == diag(*values)
        return p

    def frequency(values):
        p = potential(values)
        return p[r, r]-p[0, 0]-Rational(values[-1]-values[0], lam)

    # Independent rank check on all traceless diagonals, with and without spin.
    basis = [[int(k == j)-int(k == r) for k in range(n)] for j in range(r)]
    rows = Matrix([[frequency(b) for b in basis],
                   [(z*diag(*b)).trace() for b in basis]])
    assert rows.rank() == (1 if n <= 4 else 2)

    if n >= 5:
        # Solve for an odd diagonal stream P with the required frequency gaps.
        depth = (r//2).bit_length()-1
        width = 2**depth
        p = I*diagonal_stream(n, width, lap)
        target = Matrix([(-1)**(j+1) for j in range(width)])
        w = lap(p)
        assert list((p-w/lam).diagonal())[:width] == list(I*target)
        phases = symbols(f"phase0:{depth}", nonzero=True)
        time = symbols("time", nonzero=True)
        moving = time*u+v/time
        static = zeros(n)
        hidden = u
        change = eye(n)
        old = 0
        for level, phase in enumerate(phases, 1):
            k = 2**level-1
            for _ in range(k-old):
                hidden = bracket(f, hidden)
            dual = -metric.inv()*hidden.H*metric
            assert lap(hidden) == lam*hidden and lap(dual) == lam*dual
            assert all(hidden[r-k+j, j] != 0 for j in range(k+1))
            static += phase*hidden+dual/phase
            for j in range(old+1):
                change[k-j, k-j] = 1/(phase*change[j, j])
                change[r-k+j, r-k+j] = phase*change[j, j]
            old = k
        x = w+static+moving
        stream = p+(static+moving)/lam
        assert (bracket(stream, x)-2*I*(time*u-v/time)).expand() == zeros(n)
        for mat in (x, stream):
            assert (mat*change-change*mat.subs(dict.fromkeys(phases, 1))).expand() == zeros(n)
        for g in (e, f, z):
            assert (static*g).trace().expand() == 0
        assert not (stream*x).trace().expand().has(*phases)

    # Keep the exponential sign enumeration separate from the phase test.
    if n > 18:
        print(n, "phases", depth)
        return

    # Enumerate independent swaps on the reflected diagonal.
    count = (n-2)//4
    invariants = set()
    seen = set()
    for choice in product((-1, 1), repeat=count):
        values = [0]*n
        for j, a in enumerate(choice):
            a *= j+1
            values[2*j+1] = values[r-2*j-1] = a
            values[2*j+2] = values[r-2*j-2] = -a
        values[0], values[r] = -1, 1
        w = I*diag(*values)
        p = I*potential(values)
        assert w.trace() == 0 and lap(p) == w
        assert bracket(p, w) == zeros(n)
        for h, sign in ((u, 1), (v, -1)):
            assert bracket(p, h)+bracket(h/lam, w) == sign*I*omega*h
        # Both corner modes share the same multiplier, so all their
        # mutual contributions cancel. Check invariants at phase one.
        x, stream = w+u+v, p+(u+v)/lam
        assert x.H*metric == -metric*x
        assert bracket(stream, x) == I*omega*(u-v)
        spin = tuple((x*g).trace() for g in (e, f, z))
        invariants.add((spin, (stream*x).trace(), tuple(x.charpoly().all_coeffs())))
        seen.add(tuple(values))
    assert len(invariants) == 1 and len(seen) == 2**count
    print(n, "phases", depth if n >= 5 else 0, "fixed-spin nullity", r-rows.rank(),
          "diagonal examples", len(seen))


def check_moments(width, modes, first, variable=None):
    """Vary one phase and detect its first spectral obstruction."""
    if variable is None:
        variable = modes[-1]
    n = 2*width+1
    r = n-1
    e, f, z = ladder(n)

    def lap(x):
        return bracket(z, bracket(z, x))+bracket(e, bracket(f, x))-bracket(z, x)

    p = diagonal_stream(n, width, lap)
    phase = symbols("q", nonzero=True)
    upper, lower = f**r, e**r
    x = lap(p)+upper+lower
    for k in range(1, width):
        lower, upper = bracket(f, lower), bracket(upper, e)
        if k in modes:
            q = phase if k == variable else 1
            x += q*lower+upper/q
    assert (bracket(p-lap(p)/(r*n), x)-2*(e**r-f**r)).expand() == zeros(n)
    power = eye(n)
    for degree in range(1, first+1):
        power = (power*x).expand()
        moment = power.trace().expand()
        if degree < first:
            assert not moment.has(phase)
        else:
            coeff = moment.coeff(phase, 1)
            assert coeff > 0
            assert (moment-moment.subs(phase, 1)-coeff*(phase+1/phase-2)).expand() == 0
    # Direct unshifted comparison at the common even cutoff for this width.
    aligned = x.subs(phase, 1)
    assert min(aligned.diagonal()) < 0 < max(aligned.diagonal())
    cutoff = 2*(width//2-1)
    assert (aligned**cutoff).trace() > (x.subs(phase, -1)**cutoff).trace()
    print("width", width, modes, "first phase-sensitive moment", first, "cutoff", cutoff)


def phase_rank(modes):
    """Dimension of attainable phase increments under diagonal conjugation."""
    if not modes:
        return 0
    b = max(modes)+1
    unit = eye(2*b+len(modes))
    rows = [unit[b, :]-unit[0, :]]  # fixed moving corner
    for i, k in enumerate(modes):
        rows.extend(unit[b+k-j, :]-unit[j, :]-unit[2*b+i, :] for j in range(k+1))
    equations = Matrix.vstack(*rows)
    return len(modes)+equations[:, :2*b].rank()-equations.rank()


def relations(modes):
    """Record Laurent exponents when a reduced mode collides with an existing one."""
    active = {k: tuple(int(k == j) for j in modes) for k in modes}
    constraints = []
    while len(active) > 1:
        k = max(active)
        v = active.pop(k)
        m = max(active)
        t = 2*m-k
        if t < 0:
            continue
        w = tuple(2*x-y for x, y in zip(active[m], v))
        if t in active:
            constraints.append(tuple(x-y for x, y in zip(active[t], w)))
        else:
            active[t] = w
    return constraints


def weighted_graph(modes, weights):
    width = max(modes)+1
    graph = [[] for _ in range(2*width)]
    for k, weight in zip(modes, weights):
        for j in range(k+1):
            right = width+k-j
            graph[j].append((right, weight))
            graph[right].append((j, -weight))
    return graph


def first_cycle(modes, weights):
    """Shortest closed walk with nonzero signed weight, using BFS from each left vertex."""
    graph = weighted_graph(modes, weights)
    width = len(graph)//2
    best = 2*width+1
    for root in range(width):
        depth, total, queue = {root: 0}, {root: 0}, [root]
        for x in queue:
            for y, weight in graph[x]:
                if y not in depth:
                    depth[y] = depth[x]+1
                    total[y] = total[x]+weight
                    queue.append(y)
                elif total[y] != total[x]+weight:
                    best = min(best, depth[x]+depth[y]+1)
    return best


def first_harmonics(modes, vector):
    """Return first detecting order and absolute harmonics by exact walk propagation."""
    graph = weighted_graph(modes, vector)
    width = len(graph)//2
    scale = sum(v*v for v in vector)
    walks = {(j, j, 0) for j in range(width)}
    for degree in range(1, 2*width+1):
        walks = {(root, y, total+weight) for root, x, total in walks
                 for y, weight in graph[x]}
        values = {abs(total) for root, x, total in walks if root == x and total}
        if values:
            assert all(w % scale == 0 for w in values)
            return degree, {w//scale for w in values}
    raise AssertionError("expected a nonzero cycle")


def check_one_relation():
    count = 0
    for length in range(3, 7):
        for modes in combinations(range(1, 34, 2), length):
            constraints = relations(modes)
            if len(constraints) != 1:
                continue
            vector, = constraints
            degree = first_cycle(modes, vector)
            assert gcd(*vector) == 1
            assert sum(map(abs, vector)) <= degree < 2*sum(map(abs, vector))
            assert first_harmonics(modes, vector) == (degree, {1})
            count += 1
    print(count, "single-relation supports passed the length test")
    modes = (3, 11, 17, 33)
    assert relations(modes) == [(-2, 2, 1, -1)]
    assert phase_rank(modes) == 3
    assert first_cycle(modes, relations(modes)[0]) == 8
    modes = (3, 11, 33, 49)
    vector, = relations(modes)
    assert vector == (-2, 2, 1, -1)
    assert phase_rank(modes) == 3
    assert first_cycle(modes, vector) == 12 == 2*sum(map(abs, vector))
    assert first_harmonics(modes, vector) == (12, {1})
    print(modes, "length test fails, first harmonic alone detected at order 12")


def check_triples():
    """Compare the three-mode criterion with the original conjugation equations."""
    total = 0
    for a, b, c in combinations(range(12), 3):
        g = gcd(b-a, c-b)
        p, q = (b-a)//g, (c-b)//g
        modes = tuple(2*j+1 for j in (a, b, c))
        active = b >= g*(p+q-1)
        assert phase_rank(modes) == (2 if active else 3)
        if active:
            left = [g*((i*p) % (p+q)) for i in range(p+q)]
            right = [b-j for j in left[1:]+left[:1]]
            assert min(right) >= 0 and len(set(right)) == p+q
            assert sorted(i+j for i, j in zip(left, right)) == [a]*q+[c]*p
        total += 1
    print(total, "three-mode rank comparisons passed")


def check_reference():
    """Independent characteristic polynomials for arbitrary nonreal phases."""
    n, width = 17, 8
    e, f, z = ladder(n)

    def lap(x):
        return bracket(z, bracket(z, x))+bracket(e, bracket(f, x))-bracket(z, x)

    p = diagonal_stream(n, width, lap)
    base = lap(p)+e**(n-1)+f**(n-1)
    lower, upper = e**(n-1), f**(n-1)
    bands = {}
    for k in range(1, width):
        lower, upper = bracket(f, lower), bracket(upper, e)
        if k % 2:
            bands[k] = lower, upper

    def data(modes, phases):
        x = base.copy()
        for k, t in zip(modes, phases):
            u, v = bands[k]
            x += t*u+v/t
        x = x.expand()
        return x.charpoly().all_coeffs(), (x**6).trace().expand()

    # Reduced sums 1, 2, 3 have invariant alpha*gamma/beta^2.
    alpha, beta, gamma = (3+4*I)/5, (5+12*I)/13, I
    ref = alpha, beta, gamma
    other = alpha, beta, -gamma
    same = alpha*I, beta, -I*gamma
    conjugate = tuple(t.conjugate() for t in ref)
    modes = (3, 5, 7)
    baseline = data(modes, ref)
    assert baseline == data(modes, same) == data(modes, conjugate)
    assert all(u != v for u, v in zip(baseline, data(modes, other)))
    # Reduced sums 0, 1, 3 are below the threshold.
    assert data((1, 3, 7), ref) == data((1, 3, 7), other)
    print("Nonreal reference phase comparisons passed")


def check_elimination():
    """Check the discriminant identity and two synthetic degeneracies."""
    A, B, C, s, y, z = symbols("A B C s y z")
    w = s-B*y
    x = w-C*z
    conic = (x**2+A**2*(y**2+z**2-1)-2*A*x*y*z).as_poly(z)
    disc = 4*A**2*(1-y**2)*(A**2+C**2+2*A*C*y-w**2)
    assert (conic.discriminant()-disc).expand() == 0
    assert (conic.LC()-A**2-C**2-2*A*C*y).expand() == 0

    # A,B,C = -1,-2,-3. First take d=2y and u=0.
    fixed = conic.as_expr().subs({A: -1, B: -2, C: -3, s: 0})
    assert fixed.subs(y, 0).expand() == 10*z**2-1
    cleared = ((2*y)**2*fixed.subs(z, 0)).expand()
    assert cleared == 20*y**4-4*y**2
    # Now d=2y+1 and u=-5y/2. The degree-four term cancels.
    den = 2*y+1
    reduced = (den**2*fixed.subs(z, -5*y/(2*den))).cancel()
    assert 0 <= reduced.as_poly(y).degree() < 4


def check_diagonal_gaps():
    """Cramer numerators for the alternating width-eight stream, all r >= 16."""
    t = symbols("t")
    r = 16+t

    def edge(j):
        return (j+1)*(r-j)

    block = diag(*(r*(r+1)-edge(j-1)-edge(j) for j in range(8)))
    for j in range(7):
        block[j, j+1] = block[j+1, j] = -edge(j)

    def numerator(j):
        m = block.copy()
        m[:, j] = Matrix([1]*8)
        return m.det(method="domain-ge")

    values = [numerator(j) for j in range(8)]
    order = (0, 1, 2, 3, 4, 7, 5, 6)
    for i, j in zip(order, order[1:]):
        gap = (values[j]-values[i]).as_poly(t)
        assert gap.degree() in (12, 13) and min(gap.all_coeffs()) > 0
    print("Seven ordered diagonal gaps passed for r >= 16")


def check_recovery(m, a, b, lam, p, q):
    """Certify a nonsingular five-by-five system uniformly over unit phases."""
    x, y, z, w, s, t = symbols("x y z w s t")

    def real_coeffs(poly):
        result = []
        for h in poly.as_poly(lam).all_coeffs():
            dc = h.expand().as_coefficients_dict()
            result.append(dc[1]+2*sum(dc[k]*v for k, v in zip(
                (a, b, a*b, a*b**2), (x, y, z, w))))
        return result

    def pair(row, j):
        return sum((-1)**i*row[i]*row[j-i] for i in range(len(row))
                   if 0 <= j-i < len(row))

    left, minor = real_coeffs(p), real_coeffs(q)
    bridge = m[0, -1]*m[-1, 0]
    coeffs = [(pair(left, j)-bridge*pair(minor, j-2)).expand()
              for j in range(4, 17, 2)]
    substitutions = {}
    bounds = []
    for h, target, pivot in zip(coeffs, (s, t), (x, w)):
        poly = h.as_poly(x, y, z, w)
        assert poly.total_degree() == 1 and h.coeff(pivot) != 0
        bounds.append(sum(abs(c) for c in poly.coeffs())-abs(poly.TC()))
        residual = h-h.coeff(pivot)*pivot-poly.TC()
        substitutions[pivot] = (target-residual.xreplace(substitutions))/h.coeff(pivot)
    assert not substitutions[x].has(w)

    rows = []
    for h in coeffs[2:]:
        poly = h.xreplace(substitutions).as_poly(y, z)
        assert poly.total_degree() <= 2
        rows.append([poly.coeff_monomial(k) for k in (y, z, y*y, y*z, z*z)])
    det = Matrix(rows).det(method="domain-ge").as_poly(s, t)
    assert det.total_degree() <= 1
    assert abs(det.TC()) > sum(abs(det.coeff_monomial(k))*bound
                               for k, bound in zip((s, t), bounds))

    # Compare every coefficient with a fresh 16-vertex determinant.
    first, second = (3+4*I)/5, (5+12*I)/13
    phases = {a: first, b: second}
    real = {v: k.expand().as_real_imag()[0] for v, k in zip(
        (x, y, z, w), (first, second, first*second, first*second**2))}
    ends = list(range(8))+list(range(m.rows-8, m.rows))
    direct = m.extract(ends, ends).subs(phases).expand().charpoly().all_coeffs()
    assert [h.subs(real) for h in coeffs] == direct[4::2]


def check_weak(m, group, a, b, lam):
    """Certify a dyadic multiplier box with weighted inverse error at most 1/2."""
    scales = symbols("h1 h3 h5 h7")
    block = m.extract(group, group)
    for i, j in product(range(8), repeat=2):
        if i != j and block[i, j] != 0:
            block[i, j] *= scales[i % 4+j % 4]
    p = block.charpoly(lam).as_expr().expand()
    q = block[1:, 1:].charpoly(lam).as_expr().expand()
    d = [block[i, i] for i in (0, 4, 1, 5, 2, 6, 3, 7)]
    assert d[6] < d[5] < d[7] < d[4] < d[3] < d[2] < d[1] < d[0] < 0
    bridge = m[0, -1]*m[-1, 0]
    modes = ((1, 0, (1, 2, 1, 0)), (0, 1, (0, 1, 2, 1)),
             (1, 1, (1, 1, 1, 1)), (1, 2, (1, 0, 3, 2)))
    radius = symbols("radius")

    def bounds(poly, point):
        # Each pair gives the signed value at zero and a coefficient
        # majorant including the absolute constant, grouped by total degree.
        def majorant(expr, powers=(0, 0, 0, 0)):
            terms = expr.as_poly(*scales)
            total = 0
            for mon, coeff in terms.terms():
                if coeff:
                    assert all(k >= v for k, v in zip(mon, powers))
                    total += abs(coeff)*radius**(sum(mon)-sum(powers))
            return terms.coeff_monomial(powers), total

        value = poly.subs(lam, point).expand()
        rest = value
        columns = []
        for i, j, powers in modes:
            term = value.coeff(a, i).coeff(b, j)
            mon = a**i*b**j
            rest -= term*(mon+1/mon)
            columns.append(majorant(term, powers))
        rest = rest.expand()
        assert not rest.has(a, b)
        base, bound = majorant(rest)
        for (_, total), (_, _, powers) in zip(columns, modes):
            bound += 2*total*radius**sum(powers)
        return base, bound, columns

    rows, errors = [], []
    for point in d[2:6]:
        row, error = zeros(1, 4), zeros(1, 4)
        for poly, weight in ((p, 1), (q, bridge)):
            plus, minus = bounds(poly, point), bounds(poly, -point)
            for (_, _, columns), (base, bound, _) in ((plus, minus), (minus, plus)):
                for k, (lead, total) in enumerate(columns):
                    row[k] += weight*base*lead
                    error[k] += weight*(bound*total-abs(base*lead))
        rows.append(list(row))
        errors.append(list(error))

    # Work with half the bridge measurements to absorb Laurent pairing.
    limit = Matrix(rows)
    inverse = limit.inv().applyfunc(abs)
    weights = Matrix([max(limit.col(i).applyfunc(abs)) for i in range(4)])
    sums = diag(*weights)*inverse*Matrix(errors)*weights.applyfunc(lambda w: 1/w)
    polys = [h.as_poly(radius) for h in sums]
    assert all(h.TC() == 0 and min(h.all_coeffs()) >= 0 for h in polys)

    def passes(k):
        return all(2*h.eval(Rational(1, 2**k)) <= 1 for h in polys)

    lo, hi = -1, 1
    while not passes(hi):
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if passes(mid):
            hi = mid
        else:
            lo = mid
    assert passes(hi) and (hi == 0 or not passes(hi-1))
    print(f"N={m.rows} certified multiplier ceiling 2^-{hi}")
    return hi, weights, inverse, d[2:6]


def check_blocks(xmat, a, b, scale):
    """Check unit amplitudes or force A=C by scaling mode seven."""
    r = xmat.rows-1
    m = xmat.copy()
    for j in range(8):
        m[r-7+j, j] *= scale
        m[j, r-7+j] *= scale
    group = [0, 2, 4, 6, r-1, r-3, r-5, r-7]
    lam = symbols("lam")

    def polynomial(indices):
        return m.extract(indices, indices).charpoly(lam).as_expr().expand()

    def block(indices, terms):
        p = polynomial(indices)
        reflected = polynomial([r-j for j in indices])
        assert (reflected-(-1)**len(indices)*p.subs(lam, -lam)).expand() == 0
        parts = [p.coeff(a, i).coeff(b, j) for i, j in terms]
        rest = p
        for (i, j), part in zip(terms, parts):
            mon = a**i*b**j
            rest -= part*(mon+1/mon)
        assert not rest.expand().has(a, b)
        return p, parts

    p, (px, _, pz, pw) = block(group, [(1, 0), (0, 1), (1, 1), (1, 2)])
    q, (qy,) = block(group[1:], [(0, 1)])
    assert qy.as_poly(lam).degree() == 3
    check_recovery(m, a, b, lam, p, q)
    if scale == 1:
        k, *_ = check_weak(m, group, a, b, lam)
        if 17 <= m.rows <= 22:
            assert k == (59, 64, 69, 73, 78, 83)[m.rows-17]
        return
    assert px.coeff(lam, 4) == pz.coeff(lam, 4) != 0
    assert (pz-px-pw).as_poly(lam).degree() == 3

    # Independent full determinant at an imaginary argument and nonreal phases.
    sub = {a: (3+4*I)/5, b: (5+12*I)/13, lam: I}
    expected = p*p.subs(lam, -lam)+m[r, 0]*m[0, r]*q*q.subs(lam, -lam)
    for j in range(8, r-7):
        expected *= lam-m[j, j]
    actual = (I*eye(r+1)-m.subs(sub)).det(method="domain-ge")
    assert (expected.subs(sub)-actual).expand() == 0


def four_matrix(n):
    """Rational ladder matrix with symbolic invariant phases and corner c=r!."""
    if n < 17:
        raise ValueError("Width eight requires N >= 17")
    e, f, z = ladder(n)
    r = n-1

    def lap(x):
        return bracket(z, bracket(z, x))+bracket(e, bracket(f, x))-bracket(z, x)

    p = diagonal_stream(n, 8, lap)
    u, v = e**r, f**r
    xmat = lap(p)+u+v
    a, b = symbols("a b", nonzero=True)
    for k in range(1, 8):
        u, v = bracket(f, u), bracket(v, e)
        if k % 2:
            phase = {1: a, 3: 1, 5: 1, 7: b}[k]
            xmat += phase*u+v/phase
    return xmat, a, b


def multiplier_ceiling(n, corner=None):
    """Return k certifying (0, 2^-k] in each mode for a rational corner."""
    m, a, b = corner_matrix(n, corner)
    r = n-1
    return check_weak(m, [0, 2, 4, 6, r-1, r-3, r-5, r-7], a, b, symbols("lam"))[0]


def corner_matrix(n, corner):
    m, a, b = four_matrix(n)
    if corner is not None:
        c = Rational(corner)
        if c == 0:
            raise ValueError("The corner must be nonzero")
        m[-1, 0], m[0, -1] = c/factorial(n-1), c*factorial(n-1)
    return m, a, b


def phase_chord_squared(n, multipliers, error, corner=None):
    """Bound squared phase diameter modulo conjugation for full spectral L1 noise."""
    h = tuple(map(Rational, multipliers))
    error = Rational(error)
    if len(h) != 4 or min(h) <= 0 or error < 0:
        raise ValueError("Need four positive multipliers and nonnegative error")
    m, a, b = corner_matrix(n, corner)
    r = n-1
    group = [0, 2, 4, 6, r-1, r-3, r-5, r-7]
    k, weights, inverse, points = check_weak(m, group, a, b, symbols("lam"))
    if max(h) > Rational(1, 2**k):
        raise ValueError("Outside the certified multiplier box")

    # Tr(X^2) on the two reflected groups and their bridge, phases cancel.
    block = m.extract(group, group).subs({a: 1, b: 1})
    for i, j in product(range(8), repeat=2):
        if i != j and block[i, j] != 0:
            block[i, j] *= h[i % 4+j % 4]
    energy = 2*((block*block).trace()+m[0, -1]*m[-1, 0])
    bound = isqrt(int(energy))+1
    assert bound**2 >= energy
    # Two admissible spectra differ by <= 2*error. F uses half the product.
    residual = Matrix([error*(abs(t)+bound)**15 for t in points])
    weighted = 2*max(diag(*weights)*inverse*residual)
    i, j, l, p = h
    monomials = (i*j**2*l, j*l**2*p, i*j*l*p)
    delta = min(2, max(weighted/(weights[q]*monomials[q]) for q in range(3)))
    return min(4, delta**2+8*delta)


def check_noise():
    def distance(u, v):
        return sum(abs(i-j) for i, j in zip(sorted(u), sorted(v)))

    for u, v, fixed in product(product(range(3), repeat=2), repeat=3):
        assert distance(u+fixed, v+fixed) == distance(u, v)

    # Squared max chord distance after one common choice of conjugation.
    phases = (Rational(1), Rational(-1), I, -I, (3+4*I)/5, (3-4*I)/5)
    for a, b, c, d in product(phases, repeat=4):
        def real(z):
            return (z+z.conjugate()).expand()/2
        delta = max(abs(real(z)) for z in (a-c, b-d, a*b-c*d))
        chord = min(max(2-2*real(a*u), 2-2*real(b*v))
                    for u, v in ((c, d), (c.conjugate(), d.conjugate())))
        assert chord <= delta**2+8*delta


    h = Rational(1, 2**71)
    assert 0 < phase_chord_squared(17, [h]*4, Rational(1, 2**200), '1/2') < Rational(1, 10**9)
    m, a, b = corner_matrix(17, '1/2')
    m = m.subs({a: 1, b: 1})
    for i, j in product(range(17), repeat=2):
        if i != j and abs(i-j) != 16:
            m[i, j] *= h
    char = m.charpoly()
    assert char.gcd(char.diff()).degree() == 0
    print("Noise bounds and simple aligned spectrum passed")


def check_four(n):
    """Two invariant phases, with exact Laurent coefficients and elimination."""
    xmat, a, b = four_matrix(n)
    coeffs = xmat.charpoly().all_coeffs()
    terms = (a, b, a*b, a*b**2)
    rows = []
    for degree in (4, 6):
        poly = coeffs[degree].expand()
        row = [poly.as_coefficients_dict()[t] for t in terms]
        assert (poly-sum(c*(t+1/t) for c, t in zip(row, terms))).expand().is_Rational
        rows.append(row)
    (A, B, C, zero), (D, E, F, G) = rows
    assert zero == 0 and A < 0 and B < 0 and C < 0 and G < 0
    assert len({A, B, C}) == 3
    for scale in (1, A/C):
        check_blocks(xmat, a, b, scale)
    print(n, 'two-class recovery passed for both amplitude choices')
    K = (D-G)*B-A*E
    assert abs(A*F-C*(D-G)) > abs(2*A*G)
    assert (A*A+B*B)*G+B*K != 0

    # Generate observed coefficients independently at two specific phase pairs.
    y = symbols("y")
    for first, second in ((1, 1), ((3+4*I)/5, (5+12*I)/13)):
        actual = xmat.subs({a: first, b: second}).expand().charpoly().all_coeffs()
        s, t = [(actual[j]-coeffs[j].expand().as_coefficients_dict()[1])/2 for j in (4, 6)]
        den = A*F-C*(D-G)+2*A*G*y
        num = A*t-(D-G)*s+K*y
        xn = (s-B*y)*den-C*num
        poly = (xn**2+A**2*((y**2-1)*den**2+num**2)-2*A*xn*y*num).as_poly(y)
        assert poly.degree() == 4
        assert poly.eval((second+1/second).expand()/2 if second != 1 else 1) == 0
    print(n, "two-relation quartic certificate passed")


def check_phase_counts():
    best = 0
    for width in range(2, 17, 2):
        for flags in product((False, True), repeat=width//2-1):
            modes = tuple(2*i+1 for i, used in enumerate(flags) if used)+(width-1,)
            rank = phase_rank(modes)
            assert rank == len(modes)-len(relations(modes)), modes
            best = max(best, rank)
        assert best == width.bit_length()-1
    print("All 255 nonempty odd mode sets through width 16 passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check_phase_counts()
    check_elimination()
    check_diagonal_gaps()
    check_noise()
    assert multiplier_ceiling(17, '1/2') == 71
    check_triples()
    check_one_relation()
    check_moments(18, (1, 3, 11, 17), 6)
    check_reference()
    for n in range(17, 23):
        check_four(n)
    for m in range(2, 6):
        check_moments(4*m-2, (2*m-3, 2*m-1, 4*m-3), 2*m)
    for h in range(3, 8):
        for width in (2*h, 2*h+1):
            check_moments(width, (1, 2*h-3, 2*h-1), 2*h-2, variable=1)
    for size in (*range(3, 19), 33, 65):
        check(size)
