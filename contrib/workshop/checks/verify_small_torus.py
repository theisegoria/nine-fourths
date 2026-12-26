"""Exact torus checks for docs/SMALL_TORUS.md. Requires SymPy."""
from itertools import product
import sympy as s


def clean(m):
    return m.applyfunc(s.expand)


def comm(a, b):
    return a*b - b*a


def operators(n, q):
    u = s.diag(*(q**i for i in range(n)))
    v = s.Matrix(n, n, lambda i, j: int(i == (j+1) % n))
    for a, b in list(product(range(n), repeat=2))[1:]:
        m = clean(u**a * v**b)
        centred = min(a, n-a)**2 + min(b, n-b)**2
        assert centred == int(a != 0) + int(b != 0)
        lap = comm(u, comm(u.H, m)) + comm(v, comm(v.H, m))
        assert clean(lap - (6-n)*centred*m) == s.zeros(n)
    return u, v


# Each word is a monomial in output coordinates 0 through 7.
# Apply the coefficient once to each distinct member of its orbit.
SEEDS = """
00000005577 1
00000014557 -2
00000025566 1
00000045777 1
00000114455 1
00000114567 4
00000125666 -2
00000125777 2
00000144577 -3
00000145556 -1
00000234466 1
00000234557 2
00000244477 1
00000244556 -2
00000245667 1
00000255577 -2
00000445557 1
00000455677 -2
00001114456 -2
00001115577 1
00001124577 -6
00001125556 2
00001126666 1
00001126777 -2
00001144457 3
00001144677 3
00001155557 1
00001224477 1
00001224556 2
00001225667 2
00001234455 -2
00001234567 -8
00001244447 -2
00001244566 3
00001245557 -1
00001246667 -1
00001247777 1
00001255677 6
00001444555 -1
00001445567 1
00002225577 2
00002235666 2
00002235777 -2
00002244466 1
00002244557 -2
00002245677 1
00002255566 -2
00002344446 -2
00002345556 5
00002444567 -1
00002446677 -2
00002455666 -3
00004445577 1
00004456777 -2
00011124457 6
00011125566 -4
00011144467 -3
00011224447 -2
00011224566 -6
00011225557 4
00011226667 -2
00011234456 8
00011235577 -5
00011244555 1
00011244666 -1
00011244777 -1
00011245567 1
00011256677 -5
00011445667 -2
00012224466 1
00012224557 -2
00012225677 -2
00012234446 2
00012234577 12
00012235556 -6
00012236777 4
00012244567 1
00012246677 -2
00012255666 4
00012255777 -5
00012344457 -3
00012344677 -12
00012444667 5
00012445577 4
00012555667 5
00022245666 1
00022255567 2
00022334455 1
00022334567 4
00022344566 -6
00022355677 -9
00022455667 1
00023445567 4
00112234457 -12
00112235566 12
00112244667 6
00112445677 6
"""


def equation():
    """Sparse degree-11 equation, indexed by sorted words of variable indices."""
    labels = [(1, 0), (2, 0), (0, 1), (0, 2), (1, 1), (2, 2), (1, 2), (2, 1)]
    perms = [tuple(labels.index((j, i)) for i, j in labels),
             tuple(labels.index(((i+j) % 3, (i-j) % 3)) for i, j in labels)]
    terms = {}
    for row in SEEDS.splitlines():
        if not row:
            continue
        word, coeff = row.split()
        todo = [tuple(map(int, word))]
        assert len(word) == 11 and todo[0] not in terms
        while todo:
            m = todo.pop()
            if m in terms:
                continue
            terms[m] = int(coeff)
            todo.extend(tuple(sorted(p[i] for i in m)) for p in perms)
    return terms


def evaluate(target):
    """Return the equation and its gradient, with no divisions at zero."""
    from math import prod
    value = 0
    gradient = [0]*8
    for word, k in equation().items():
        coords = [target[i] for i in word]
        value += k*prod(coords)
        for j, i in enumerate(word):
            gradient[i] += k*prod(coords[:j]+coords[j+1:])
    return value, gradient


def classify(target):
    """Decide complex attainability on the smooth locus for Q(i) targets.

    For conjugate-paired targets this also decides real attainability.
    """
    if len(target) != 8:
        raise ValueError("Expected eight normalized coordinates")
    entries = [s.sympify(x, strict=True) for x in target]
    if any(x.has(s.Float) for x in entries):
        raise ValueError("Use exact Gaussian rationals")
    point = [s.QQ_I.from_sympy(x) for x in entries]
    value, gradient = evaluate(point)
    if value:
        return "outside hypersurface"
    if not any(gradient):
        return "singular: undecided"

    # For each block, sum by character exponent. A + B*q + C*q² = 0
    # over Q(i) iff A = B = C, since q is a primitive cube root.
    for p, r in product(range(3), repeat=2):
        for start, u, v in [(0, p, r), (4, p+r, p-r)]:
            sums = [s.QQ_I.zero]*3
            for k, exponent in enumerate((u, -u, v, -v)):
                sums[exponent % 3] += point[start+k]
            if not sums[0] == sums[1] == sums[2]:
                break
        else:
            return "smooth: missed"
    return "smooth: attained"


def fibre_status(target):
    """Return (complex, real-form) existence for paired Q(i) targets.

    Requires z3-solver for nonempty charts. A solver failure raises
    instead of turning an unknown into a negative answer.
    """
    t = [s.sympify(x, strict=True) for x in target]
    if len(t) != 8 or any(t[k ^ 1] != t[k].conjugate() for k in range(8)):
        raise ValueError("Expected four conjugate pairs")
    if any(x.has(s.Float) for x in t):
        raise ValueError("Use exact Gaussian rationals")
    parts = [r for z in t[::2] for r in z.as_real_imag()]
    if not all(r.is_Rational for r in parts):
        raise ValueError("Use exact Gaussian rationals")
    if not any(parts):
        return True, True

    v = s.symbols("x:8", real=True)
    a, b, c, d = [v[k]+s.I*v[k+1] for k in range(0, 8, 2)]
    A, B, C, D = [z.conjugate() for z in (a, b, c, d)]
    forms = (B*c-b*d, a*D-A*c, B*d-A*D, A*C-b*c)
    real_forms = [r for z in forms for r in z.expand().as_real_imag()]
    possible = False
    for k in range(4):
        free = v[:k]+v[k+1:]
        equations = [(p-r).subs(v[k], 1) for p, r in zip(real_forms, parts)]
        basis = s.groebner(equations, *free, order="grevlex", domain=s.QQ)
        if list(basis) == [1]:
            continue
        possible = True
        import z3
        solver = z3.SolverFor("QF_NRA")
        variables = [z3.Real(str(x)) for x in free]
        for poly in basis.polys:
            expr = 0
            for powers, coeff in poly.clear_denoms(convert=True)[1].terms():
                term = int(coeff)
                for variable, power in zip(variables, powers):
                    for _ in range(power):
                        term *= variable
                expr += term
            solver.add(expr == 0)
        result = solver.check()
        if result == z3.sat:
            return True, True
        if result != z3.unsat:
            raise RuntimeError(solver.reason_unknown())
    return possible, False


def cutoff_checks(at, sums, inv):
    """Polynomial identities for the three possible error orders."""
    a, b, c, d, e, g, r = s.symbols("ha hb hc hd he hg ratio")
    i = s.I
    h = s.Matrix([a+i*b, a-i*b, -a+i*c, -a-i*c,
                  d+i*e, d-i*e, -d+i*g, -d-i*g])
    k = clean(-inv*at(h))

    def cross(x, y):
        return clean(at(x+y)-at(x)-at(y))

    def verify(vector, expected):
        assert all(s.expand(x-y) == 0 for x, y in zip(sums(vector), expected))

    p = b*(e-g)-c*(e+g)
    verify(at(h), (-8*a*d-2*p, 8*a*d-2*p))
    cubic = cross(h, k)
    u, v = b*(e-g)+c*(e+g), e**2-g**2
    w, z = b**2-c**2, b*(e+g)-c*(e-g)
    verify(3*cubic.subs(d, 0), (4*a*(u-v), -4*a*(2*u+v)))
    verify(3*cubic.subs(a, 0), (4*d*(w-2*z), 4*d*(w+z)))

    # Specialize before expanding the quartic to keep the check small.
    sub = {a: 0, d: 0, e: r*(b+c), g: r*(b-c)}
    ell = clean(-inv*cubic.subs(sub))
    quartic = at(k.subs(sub)) + cross(h.subs(sub), ell)
    scale = -4*b*c*r*(b-c)*(b+c)
    verify(3*quartic, (scale*(r-1)*(2*r-1), scale*(r+1)*(2*r+1)))

    for constraints in [
        {a: 0, b: 0, c: 0}, {d: 0, e: 0, g: 0},
        {d: 0, c: 0, g: e}, {d: 0, b: 0, g: -e},
        {a: 0, b: c, g: 0}, {a: 0, b: -c, e: 0},
    ]:
        point = h.subs(constraints)
        assert sums(at(point)) == (0, 0)
        basis = point.jacobian([a, b, c, d, e, g]).columnspace()
        assert len(basis) == 3
        for row in s.Matrix.hstack(*basis).T.nullspace():
            assert s.expand(row.dot(k.subs(constraints))) == 0
    print("Quadratic, cubic, quartic and six invariant subspaces passed")


def approximation_checks(f, variables, q):
    """Check all candidate base directions and the projected Taylor terms."""
    one = s.ones(8, 1)
    block = s.eye(4) - s.ones(4)/4
    proj = s.diag(block, block)
    normal = s.eye(8) - proj
    jac = f.jacobian(variables).subs(dict.fromkeys(variables, 1))
    inv = (jac + normal).inv()*proj
    assert jac*inv == inv*jac == proj

    def at(point):
        return clean(f.subs(dict(zip(variables, point))))

    def sums(point):
        return tuple(s.expand(sum(point[k:k+4])) for k in (0, 4))

    def paired(point):
        return all(s.expand(point[k].conjugate()-point[k ^ 1]) == 0 for k in range(8))

    cutoff_checks(at, sums, inv)
    smooth = [1+s.I, 1-s.I, -1, -1, 1, 1, -1+2*s.I, -1-2*s.I]
    third = [-s.I, s.I, 3*s.I, -3*s.I, 4*s.I, -4*s.I, -8*s.I, 8*s.I]
    for k in range(4):
        equations = list(f.subs(variables[k], 1)-s.Matrix(third))
        free = variables[:k] + variables[k+1:]
        assert list(s.groebner(equations, *free, order="grevlex", domain=s.QQ_I)) == [1]

    cases = [
        (third, {(0, 0)}, 3, (0, -48)),
        (smooth, {(0, 0)}, 1, (s.Rational(8, 3), -s.Rational(4, 3))),
        ([1, 1, 2, 2]+[0]*4, {(0, 1), (0, 2)}, 2, (s.Rational(2, 3), 0)),
        ([1, 1, s.S.Half, s.S.Half]+[0]*4, {(1, 0), (2, 0)}, 2, (s.S.One/12, 0)),
    ]
    t = s.Symbol("t", real=True)
    for target, expected, order, coeff in cases:
        found = set()
        for a, b in product(range(3), repeat=2):
            labels = (a, -a, b, -b, a+b, -a-b, a-b, b-a)
            point = clean(s.Matrix([z*q**(j % 3) for z, j in zip(target, labels)]))
            if sums(point) != (0, 0):
                continue
            found.add((a, b))
            terms = [s.zeros(8, 1), clean(inv*point)]
            for n in range(2, order+2):
                # Coefficient of t^n by ordered shell convolution.
                coeff_n = s.zeros(8, 1)
                for j in range(1, n):
                    coeff_n += at(terms[j][:4, :].col_join(terms[n-j][4:, :]))
                terms.append(clean(-inv*coeff_n))
                assert sums(coeff_n) == (coeff if n == order+1 else (0, 0))
            assert all(paired(z) and sums(z) == (0, 0) for z in terms)
            path = one + sum((t**j*z for j, z in enumerate(terms)), s.zeros(8, 1))
            residual = clean(at(path)-t*point)
            for j in range(1, order+1):
                assert residual.applyfunc(lambda z: z.coeff(t, j)) == s.zeros(8, 1)
            lead = residual.applyfunc(lambda z: z.coeff(t, order+1))
            assert proj*lead == s.zeros(8, 1) and sums(lead) == coeff
        assert found == expected
    print("36 character tests, six expansions and four extra unit ideals passed")


def axial_status(r):
    """Complex and real attainability of (1,1,r,r,0,0,0,0) for rational r."""
    r = s.sympify(r, strict=True)
    if not r.is_Rational:
        raise ValueError("Use an exact rational slope")
    return r not in (s.S.Half, 2), bool(r == -1 or s.S.Half < r < 2)


def axial_checks(f, variables):
    """Verify the reductions in the real-coefficient slice over Q(i)."""
    x, y, h, t, u, v, p, q, r = s.symbols("x y h t u v p q r")
    coords = (x, y, h, t, u, v, p, q)
    inputs = [a + sign*s.I*b for a, b in zip(coords[::2], coords[1::2])
              for sign in (1, -1)]
    raw = f.subs(dict(zip(variables, inputs)))
    out = [s.expand(z) for a, b in zip(raw[::2], raw[1::2])
           for z in ((a+b)/2, (a-b)/(2*s.I))]
    assert s.expand(x*out[0]+h*out[2]+t*out[3]+y*out[1]) == 0
    target = [1, 0, r, 0, 0, 0, 0, 0]
    for slope, point in [
        (-1, [1, 0, 1, 0, 1, 0, 0, 0]),
        (0, [0, 0, 1, -s.I, s.S.One/4, s.I/4, -s.S.One/4, s.I/4]),
    ]:
        assert [z.subs(dict(zip(coords, point))) for z in out] == [
            1, 0, slope, 0, 0, 0, 0, 0]

    S = s.symbols("S")
    delta = r*(y*t*S-1)
    chart = {x: 1, h: -1/r, u: (S+delta)/2, p: (S-delta)/2,
             v: (y-r*t)*S/2, q: (y+r*t)*S/2}
    residual = [s.cancel(z.subs(chart)-w) for z, w in zip(out, target)]
    assert residual[:4] == [0]*4
    assert s.cancel(residual[4]+residual[6]-(r+1)*(2*y*t*S-1)) == 0
    reduced = [s.cancel(4*r*t*y*z.subs(S, 1/(2*y*t))) for z in residual[4:]]
    H = r**2*t**2 + r*y**2 - r - 1
    Y, T = r*y**2+r-2, r**2*t**2-2*r+1
    assert reduced == [s.expand(z) for z in (H, r*t*Y-y*T, -H, r*t*Y+y*T)]
    print("Axial slope reduction, inverse and exceptional witnesses passed")


def singular_checks():
    """Exercise all three outcomes on the singular axial plane."""
    assert max(sum(k < 4 for k in word) for word in equation()) == 7
    i = s.I
    for z, w, expected in [
        (0, 0, (True, True)), (1, 0, (True, False)), (i, 0, (True, True)),
        (0, 1, (True, False)), (1, 2, (False, False)),
        (i, 2*i, (True, True)), (1, -1, (True, True)),
    ]:
        target = [z, s.conjugate(z), w, s.conjugate(w), 0, 0, 0, 0]
        result = fibre_status(target)
        assert result == expected, (z, w, result)
    for slope in (-3, -1, 0, s.Rational(1, 3), s.S.Half, s.Rational(2, 3),
                  1, s.Rational(3, 2), 2, 3):
        assert fibre_status([1, 1, slope, slope, 0, 0, 0, 0]) == axial_status(slope)
    print("Seven singular targets and ten slope comparisons passed")


def certify(f, variables):
    """Substitute exactly in Z[a,A,b,B,c,C,d,D] via base-16 exponents."""
    from collections import defaultdict
    # Each exponent is at most 11, so packed exponent addition has no carries.
    images = []
    for form in f:
        images.append([(sum(e*16**j for j, e in enumerate(p)), int(c))
                       for p, c in s.Poly(form, *variables, domain=s.ZZ).terms()])
    terms = equation()
    assert terms and all(terms.values())
    total = defaultdict(int)
    for word, coeff in terms.items():
        current = {0: coeff}
        for i in word:
            nxt = defaultdict(int)
            for a, x in current.items():
                for b, y in images[i]:
                    nxt[a+b] += x*y
            current = nxt
        for a, x in current.items():
            total[a] += x
    assert not any(total.values())
    print("Exact substitution:", len(terms), "monomials,", len(total), "output coefficients zero")


def geometry(f, variables):
    """Check base locus, tangent ranks, and the normal kernel inverse."""
    x, y = variables[:4], variables[4:]
    jac = f.jacobian(variables)
    masks = list(product((0, 1), repeat=4))[1:]
    zeros = [i+j for i, j in product(masks, repeat=2)
             if f.subs(dict(zip(variables, i+j))) == s.zeros(8, 1)]
    assert zeros == [(1,)*8]

    a, A, b, B, c, C, d, D = variables
    chart = f.subs({a: 1, c: 1})
    coords = (A, b, B, C, d, D)
    basis = s.groebner(list(chart), *coords, order="lex")
    assert [p.as_expr() for p in basis.polys] == [
        A-D, b-D**2*d, B-D**2*d**2, C-D*d, d**3-1, D**3-1]
    minor = chart.jacobian(coords).extract([2, 3, 5, 0, 6, 7], range(6)).det()
    remainder = basis.reduce(minor)[1]
    assert basis.reduce(remainder**3)[1] in (729, -729)

    point = tuple(range(1, 9))
    sub = dict(zip(variables, point))
    j = jac.subs(sub)
    assert j[1:, 1:].det() == -21063
    z = s.Matrix([3009, 1889, 2257, 1405, 2395, 3363, 3435, 2783])
    assert j.T*z == s.zeros(8, 1)
    certify(f, variables)
    value, gradient = evaluate(list(map(int, f.subs(sub))))
    assert classify(list(f.subs(sub))) == "smooth: attained"
    assert classify([1, 1, 2, 2, 3, 3, 4, 4]) == "outside hypersurface"
    assert classify([1, 1]+[0]*6) == "singular: undecided"
    assert value == 0 and s.Matrix(gradient) == -1038086756*z
    assert evaluate([1, 1, 2, 2, 3, 3, 4, 4])[0] == 768320
    assert evaluate([1, 1]+[0]*6) == (0, [0]*8)
    assert max(sum(i < 2 for i in word) for word in equation()) == 7
    m = s.Matrix([f.dot(z)]).jacobian(x).T.jacobian(y)
    assert m[:3, :3].det() == -45171222016
    assert m.det() == 0
    left, = m.T.nullspace()
    right, = m.nullspace()
    image = f.subs(dict(zip(variables, list(left)+list(right))))
    expected = f.subs(sub)
    pivot = next(i for i, entry in enumerate(image) if entry)
    scalar = expected[pivot]/image[pivot]
    assert image*scalar == expected
    assert list(left/left[0]) == list(point[:4])
    assert list(right*scalar*left[0]) == list(point[4:])
    print("225 support pairs, nine simple base points, normal rank 3, inverse passed")


def missed_target(f, variables):
    """A smooth limit of real outputs missed even over C."""
    i = s.I
    target = s.Matrix([1+i, 1-i, -1, -1, 1, 1, -1+2*i, -1-2*i])
    direction = s.Matrix([-6-2*i, -6+2*i, -4*i, 4*i,
                          6-3*i, 6+3*i, -i, i])/6
    assert all(direction[k ^ 1] == direction[k].conjugate() for k in range(8))
    base = s.ones(8, 1)
    t = s.Symbol("t", real=True)

    def at(point):
        return f.subs(dict(zip(variables, point)))

    assert at(base) == s.zeros(8, 1)
    assert clean(at(base+t*direction) - t*target - t**2*at(direction)) == s.zeros(8, 1)
    # Use exact Gaussian integers even for the large intermediate sums.
    value, gradient = evaluate([s.ZZ_I.from_sympy(z) for z in target])
    assert value == s.ZZ_I.zero
    assert gradient == [s.ZZ_I(-3456)]*4 + [s.ZZ_I(-6912)]*4
    normal = [1]*4 + [2]*4
    m = s.Matrix([f.dot(normal)]).jacobian(variables[:4]).T.jacobian(variables[4:])
    assert m[:3, :3].det() == -9
    assert m*s.ones(4, 1) == m.T*s.ones(4, 1) == s.zeros(4, 1)
    jac = f.jacobian(variables).subs(dict.fromkeys(variables, 1))
    assert jac.rank() == 6
    assert jac.T*s.diag(s.ones(4, 1), s.ones(4, 1)) == s.zeros(8, 2)

    # Transversality on the blow-up chart a = c = 1.
    _, A, b, B, _, C, d, D = variables
    coords = (A, b, B, C, d, D)
    h = s.Matrix([0, A, b, B, 0, C, d, D])
    chart = (jac*h).jacobian(coords)
    assert chart.extract([0, 1, 2, 4, 5, 6], range(6)).det() == 9
    r, w = [sum(at(h)[k:k+4, :]) for k in (0, 4)]
    assert r == A*d - B*D + C*b - b*d
    assert w == A*C - A*D - B*C + B*d + D*b
    assert s.Matrix([r]).jacobian((A, b, B)).T.jacobian((C, d, D)).det() == 1
    assert s.gcd(r, w) == 1

    examples = [
        (1, [3*i, -3*i, -i, i, -2-2*i, -2+2*i, 2+8*i, 2-8*i]),
        (2, [1+i, 1-i, -1-i, -1+i, -1, -1, 1+4*i, 1-4*i]),
        (3, list(target)),
    ]
    for rank, entries in examples:
        point = s.Matrix(entries)
        assert classify(point/3) == "smooth: missed"
        assert all(point[k ^ 1] == point[k].conjugate() for k in range(8))
        assert sum(point[:4]) == sum(point[4:]) == 0
        value, gradient = evaluate([s.ZZ_I.from_sympy(z) for z in point])
        assert value == s.ZZ_I.zero
        z = [s.ZZ_I.to_sympy(g) for g in gradient]
        assert z == [z[0]]*4 + [z[4]]*4
        matrix = s.Matrix([f.dot(z)]).jacobian(variables[:4]).T.jacobian(variables[4:])
        assert matrix.rank() == rank
        solution, = s.linsolve((chart, point), coords)
        sums = [s.expand(q.subs(dict(zip(coords, solution)))) for q in (r, w)]
        assert any(sums) and z[0]*sums[0] + z[4]*sums[1] == 0

        # Independent elimination, without the implicit equation.
        for k in range(4):
            free = variables[:k] + variables[k+1:]
            equations = list(f.subs(variables[k], 1) - point)
            gb = s.groebner(equations, *free, domain=s.QQ_I, order="grevlex")
            assert list(gb) == [1]
    print("Smooth real limits, chart quadrics, normal ranks 1-3 and 12 unit ideals passed")


def check():
    u, v = operators(2, -s.S.One)
    a, b, c = s.symbols("a b c")
    assert clean(comm(s.I*(a*u+b*v), c*u*v) - 2*s.I*c*(a*v-b*u)) == s.zeros(2)
    q = (-1+s.I*s.sqrt(3))/2
    u, v = operators(3, q)
    labels = [(1, 0), (2, 0), (0, 1), (0, 2), (1, 1), (2, 2), (1, 2), (2, 1)]
    modes = [clean(q**(i*j)*u**i*v**j) for i, j in labels]
    variables = s.symbols("a A b B c C d D")
    a, A, b, B, c, C, d, D = variables
    f = s.Matrix([B*c-b*d, b*C-B*D, a*D-A*c, A*d-a*C,
                  B*d-A*D, b*D-a*d, A*C-b*c, a*c-B*C])
    for i, mode in enumerate(modes):
        assert clean(mode.H - modes[i ^ 1]) == s.zeros(3)
    for i, j in product(range(4), range(4, 8)):
        coeff = f.diff(variables[i]).diff(variables[j])
        k = next(k for k in range(8) if coeff[k])
        assert sum(abs(x) for x in coeff) == 1
        assert clean(comm(s.I*modes[i], s.I*modes[j])
                     - (q-q**2)*coeff[k]*modes[k]) == s.zeros(3)
    # Unequal mixed magnitudes are possible with both axial pairs active.
    point = (1, 1, -1, -1, -3*s.I/2, 3*s.I/2, -s.I/2, s.I/2)
    assert list(f.subs(dict(zip(variables, point)))) == [
        s.I, -s.I, 2*s.I, -2*s.I, 0, 0, 0, 0]
    approximation_checks(f, variables, q)
    axial_checks(f, variables)
    geometry(f, variables)
    missed_target(f, variables)
    jac = f.jacobian(variables)
    assert jac.subs(dict(zip(variables, (1, 1, 2, 2, 3, 3, 4, 4))))[1:, 1:].det() == -489
    assert (jac*s.Matrix([a, A, b, B, -c, -C, -d, -D])).applyfunc(s.expand) == s.zeros(8, 1)
    # Necessity on the nonzero chart. Capital variables are independent.
    chart = {D: A*c/a, d: a*C/A, B: a*c/C, b: A*C/c}
    assert s.cancel(f[4].subs(chart) - (a**3-A**3)*c/(a*A)) == 0
    assert s.cancel(f[0].subs(chart) - a*(c**2/C-C**2/c)) == 0
    assert all(s.cancel(f[i].subs(chart)) == 0 for i in (2, 3, 6, 7))
    h = s.symbols("h", real=True)
    for r in (1, q, q**2):
        z = s.I*h*r
        t = z*r/2
        point = [r, s.conjugate(r), -s.conjugate(r), -r,
                 -s.I*h/2, s.I*h/2, t, s.conjugate(t)]
        target = s.Matrix([z, s.conjugate(z)] + [0]*6)
        assert clean(f.subs(dict(zip(variables, point))) - target) == s.zeros(8, 1)
    print("Both symbols, 16 cross brackets, minor -489, scaling and three real lines passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
