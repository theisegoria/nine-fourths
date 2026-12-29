"""Exact N=4 torus rank and fibre certificates. Python 3 and SymPy."""
from sympy import I, Matrix, diag, eye, zeros, trace
U = diag(1, I, -1, -I)
V = Matrix(4, 4, lambda i, j: int((i-j) % 4 == 1))
J = U**2 * V**2
P = (I-1)*V + (1+I)*V**3 + (U+U**3)*V**2 + 2*I*U**2 + I*U**2*(V**3-V)
P = P.expand()


def comm(x, y):
    return x*y - y*x


def lap(x):
    return (comm(U, comm(U.H, x)) + comm(V, comm(V.H, x))).expand()


def field(x):
    return comm(x, lap(x)).expand()


def coords(x):
    assert x.H == -x and trace(x) == 0
    return Matrix([x[i, i].as_real_imag()[1] for i in range(3)] +
                  [z for i in range(4) for j in range(i+1, 4)
                   for z in x[i, j].as_real_imag()])


def basis():
    for i in range(3):
        yield I*(eye(4)[:, i]*eye(4)[i, :]-eye(4)[:, 3]*eye(4)[3, :])
    for i in range(4):
        for j in range(i+1, 4):
            e = zeros(4)
            e[i, j] = 1
            yield e-e.T
            yield I*(e+e.T)


def derivative(p, h):
    return (comm(h, lap(p)) + comm(p, lap(h))).expand()


def matrix(p):
    return Matrix.hstack(*(coords(derivative(p, h)) for h in basis()))


def stencil(x):
    # Independent entrywise Laplacian from note.tex, eq. laps torus.
    sigma = (2, 4, 6, 4)
    return Matrix(4, 4, lambda i, j: sigma[(j-i) % 4]*x[i, j]
                  - x[(i+1) % 4, (j+1) % 4] - x[(i-1) % 4, (j-1) % 4])


def direct(x):
    return comm(x, stencil(x)).expand()


def unrestricted(u, w, shell, rows):
    """Certify the full-target approximation path in the original stencil."""
    from sympy import symbols
    t = symbols("t", positive=True)  # reciprocal of s
    z0 = Matrix([0, -1, -1, 1, -1, 1, 0])/4
    z1 = Matrix([-1, 0, -2, 1, 0, 0, 0])/4
    z2 = Matrix([-2, 4, 0, 0, 4, 0, -1])/16
    coeff = z0/t+t*z1+t**3*z2
    even = sum((a*m for a, m in zip(coeff, shell+[I*J])), zeros(4))
    extra = U*V**2-(U*V**2).H
    stream = t*u+w/t+t**3*extra+even
    out = direct(stream)
    change = 4*comm(u, extra).expand()
    assert change != zeros(4)
    assert ((out+J*out*J-direct(P)-J*direct(P)*J)/2-t**4*change).expand() == zeros(4)
    odd = coords(((out-J*out*J)/2).expand())[rows, :]
    for entry in odd-eye(8)[:, 1]:
        assert (entry-entry.coeff(t, 4)*t**4-entry.coeff(t, 6)*t**6).expand() == 0


def odd_slice(index, system, v, u, w, shell):
    """Check the full odd slice and a real path to a missed target."""
    from sympy import symbols
    rows = [0, 1, 3, 4, 5, 7, 8, 11]
    projected = [coords(((m-J*m*J)/2).expand()) for m in basis()]
    assert Matrix.hstack(*projected)[rows, :].rank() == 8
    tests = [
        Matrix([[1, 0, -1, -2, 0, 1, -2, 2], [0, -1, -1, 0, 0, -1, 0, 0],
                [0, 0, -1, -1, 0, -1, 1, 0], [1, 0, 0, 0, 0, 0, 0, 1]]),
        Matrix([[0, 0, 3, 3, 0, -3, 3, 0], [0, -1, 3, 3, -1, -3, 3, 0],
                [0, 2, 2, -1, -1, 2, 1, 0], [0, 2, 2, -2, -1, 2, 0, 1]]),
    ]
    left = tests[index]
    block = system[rows, :]
    assert left.rank() == 4
    assert ((left[:2, :]+v*left[2:, :])*block).expand() == zeros(2, 7)
    selected = [[0, 1, 3, 4, 6, 7], [0, 1, 2, 3, 5, 6]][index]
    minor = block[selected, [0, 1, 2, 3, 4, 6]].det(method="domain-ge")
    assert minor.expand() == [2048*v**2, 1024*v**4][index]
    assert left[:, 1] == Matrix([0, -1, 2*index, 2*index])
    if index == 0:
        unrestricted(u, w, shell, rows)
        s = symbols("s", positive=True)
        coeff = Matrix([2, 4*(3*v-2), 8*v, 2*(2*v**2+2*v-1),
                        4*(v+2), 0, -1])/(16*v**2)
        even = sum((a*m for a, m in zip(coeff, shell+[I*J])), zeros(4))
        stream = u/s+s*w+s*even.subs(v, s**2)
        out = direct(stream)
        assert (out+J*out*J-direct(P)-J*direct(P)*J).expand() == zeros(4)
        odd = coords(((out-J*out*J)/2).expand())[rows, :]
        assert odd == eye(8)[:, 1]+Matrix([1, 1, -1, 1, 0, 0, 0, 0])/s**2


def odd_reachable(pencil, target, v, *, real=True):
    """Decide A(v)x = target for v > 0 (complex mode: v != 0).

    Inputs are a rational polynomial matrix and a rational column.
    Compare rank drops by counting distinct roots of Smith factors.
    """
    from sympy import Poly, QQ, oo
    from sympy.matrices.normalforms import smith_normal_form

    def profile(matrix):
        diagonal = smith_normal_form(matrix, domain=QQ[v]).diagonal()
        factors = [Poly(d, v, domain=QQ) for d in diagonal if d != 0]
        drops = 0
        for factor in factors:
            roots = factor.sqf_part()
            if roots.eval(0) == 0:
                roots = roots.exquo(Poly(v, v, domain=QQ))
            drops += roots.count_roots(0, oo) if real else roots.degree()
        return len(factors), drops

    rank, drops = profile(pencil)
    augmented, extra = profile(pencil.row_join(target))
    return rank == augmented or extra > drops


def odd_quadratics(x, y, variables, shell, v):
    """Witness an open set of pencils with two quadratic left relations."""
    from sympy import resultant
    sub = dict(zip(variables, (1, 2, 1, 3, 5, 6, 7, 8)))
    u, w = x.subs(sub), y.subs(sub)
    cols = [coords(comm(m, -2*u+2*v*w).expand()) for m in shell]
    cols.append(coords(comm(I*J, -6*u-2*v*w).expand()))
    pencil = Matrix.hstack(*cols)[[0, 1, 3, 4, 5, 7, 8, 11], :]
    f = pencil[:6, [0, 1, 2, 3, 4, 6]].det(method="domain-ge")
    g = pencil[[0, 1, 2, 3, 4, 6], [0, 1, 2, 3, 5, 6]].det(method="domain-ge")
    assert f.coeff(v, 6) and g.coeff(v, 6) and resultant(f, g, v)
    square = (-2*u+2*v*w)**2
    direction = coords((I*(square-trace(square)*eye(4)/4)).expand())
    assert Matrix.hstack(*(direction.applyfunc(lambda z: z.coeff(v, j))
                           for j in range(3))).rank() == 3
    c = pencil.subs(v, 0)
    d = pencil.subs(v, 1)-c
    linear = zeros(24, 28)
    for j in range(3):
        linear[8*j:8*j+8, 7*j:7*j+14] = c.row_join(d)
    kernel = linear.T.nullspace()
    assert len(kernel) == 2
    coeffs = Matrix.hstack(*kernel).T.reshape(6, 8)
    assert coeffs.rank() == 6
    for i in (0, 3):
        row = Matrix([[1, v, v**2]])*coeffs[i:i+3, :]
        assert (row*pencil).expand() == zeros(1, 7)

    # Prescribe the two quadratics independently. Compare against Smith form.
    pivots = list(coeffs.rref()[1])
    lift = eye(8)[:, pivots]*coeffs[:, pivots].inv()
    for root in (-1, 0, 2):
        target = lift*Matrix([-root, 1, 0, 0, -root, 1])
        assert odd_reachable(pencil, target, v) == (root > 0)
        assert odd_reachable(pencil, target, v, real=False) == (root != 0)
    assert not odd_reachable(pencil, lift*Matrix([1, 0, 1, 0, 0, 0]), v)
    assert odd_reachable(pencil, zeros(8, 1), v)

    # A rank drop at 1 alone must not give a false positive. At 2
    # the second target is consistent. Also test an isolated rank drop.
    block = Matrix([[(v-1)**2, 0], [0, 1], [0, v-2]])
    assert not odd_reachable(block, Matrix([1, 1, -1]), v)
    assert odd_reachable(block, Matrix([0, 1, 0]), v)
    assert odd_reachable(Matrix([[1, 0], [0, v-2], [v-2, 0]]),
                         Matrix([1, 0, 0]), v)
    print("Quadratic odd relations and exact Smith rank tests passed")


def ray():
    """Eliminate all other preimages of the displayed target."""
    from sympy import symbols
    variables = symbols("a b c d e f g h", real=True)
    a, b, c, d, e, f, g, h = variables
    v = symbols("v", real=True)

    def pair(w, m):
        return (w*m-(w*m).H).expand()

    x = pair(a+I*b, U)+pair(c+I*d, V)
    y = pair(e+I*f, U*V**2)+pair(g+I*h, U**2*V)
    assert lap(x) == 2*x and lap(y) == 6*y
    target = direct(P)
    even = ((target+J*target*J)/8).expand()
    odd = coords(((target-J*target*J)/2).expand())
    residual = coords(comm(x, y).expand()-even)
    equations = Matrix([c*h-d*g-1, a*h-c*f, a*g-d*f, a*f-d*g,
                        b*e-d*g, b*h-c*e-1, b*g-d*e+1])
    # Each linear expression is a combination of the seven residuals.
    multipliers = Matrix([
        [a*b*g+a*b*h-a*d*e-b*c*f, -b*c*h+b+c*d*e, b*c*g-c**2*e,
         -a*b*g-a*b*h+a*c*e+a*d*e, 0, a*a*f-a*c*g, a*a*f-a*c*g+a],
        [-a*a*g+b*b*g, -a*b*e+a*c*g, -a*b*e+a*d*h-a,
         -b*b*g-b*b*h+c*c*g+d*d*h-d, a*a*g+a*a*h-c*c*g-d*d*h+d,
         a*b*f-b*c*g+d, a*b*f-b*d*h+b-c],
        [-a*e*g+b*f*g, -b*g*g+c*e*g, b*g*h-d*e*g-e, 0,
         -b*f*g-b*f*h+c*e*f+d*e*f, b*e*f-c*f*g, b*e*f-c*f*g+f],
        [-d*e*e+d*f*f, -b*e*f+d*f*h, -b*e*f+c*f*g-f,
         b*e*g+b*e*h-c*g*g-d*h*h+g,
         -b*e*g-b*e*h+c*e*e-c*f*f+c*g*g+d*e*e-d*f*f+d*h*h-g,
         b*e*e-d*e*h-g, b*e*e-c*e*g+e+h],
    ])
    assert (multipliers*equations).expand() == Matrix([a, b-c-d, f, e+g+h])
    # Compare equation spans including constants, without solving numerically.
    terms = [p*q for p in variables[:4] for q in variables[4:]]+[1]

    def coefficients(polys):
        return Matrix([[z.coeff(t) for t in terms[:-1]] +
                       [z.subs(dict.fromkeys(variables, 0))] for z in polys])

    left, right = coefficients(residual), coefficients(equations)
    assert left.rank() == right.rank() == left.col_join(right).rank() == 7

    projected = [((m+J*m*J)/2-trace(J*m)*J/4).expand() for m in basis()]
    shell = [projected[j] for j in (0, 3, 4, 6, 7, 8)]
    assert Matrix.hstack(*(coords(m) for m in shell)).rank() == 6
    assert all(lap(m) == 4*m for m in shell)
    odd_quadratics(x, y, variables, shell, v)
    cases = [
        ((0, 1, 1, 0, 0, 0, -1, 1), [0, 1, 3, 4, 5, 8, 11], -16384*v**3),
        ((0, 0, 1, -1, -1, 0, 0, 1), [0, 1, 3, 4, 5, 7, 8], -49152*v**3*(v-1)),
    ]
    for index, (values, rows, expected) in enumerate(cases):
        sub = dict(zip(variables, values))
        jac = equations.jacobian([a, b, d, e, f, g, h])
        assert jac.subs(sub).det() == (1, -1)[index]
        assert residual.subs(sub) == zeros(15, 1)
        u, w = x.subs(sub), y.subs(sub)
        cols = [coords(comm(m, -2*u+2*v*w).expand()) for m in shell]
        cols.append(coords(comm(I*J, -6*u-2*v*w).expand()))
        system = Matrix.hstack(*cols)
        odd_slice(index, system, v, u, w, shell)
        minor = system.row_join(odd)[rows, [0, 1, 2, 3, 4, 6, 7]]
        assert (minor.det(method="domain-ge")-expected).expand() == 0
        if expected.subs(v, 1) == 0:
            assert (u+w+(P-J*P*J)/2).expand() == zeros(4)
            assert system.subs(v, 1).rank() == 6
    assert direct(I*P) == -target
    print("Both normalized Jacobians and unrestricted fourth-order path passed")
    print("Odd slice: both rank certificates and symbolic limit path passed")
    print("Explicit ray: even equations, both augmented minors and surviving line passed")


def quartic():
    """Generic even projection and two exact specialization checks."""
    from sympy import Rational, Poly, cancel, gcd, resultant, symbols
    s, t, z = symbols("s t z")
    data = symbols("D U W A B M N")
    D, u, w, k, B, M, N = data
    x = (w-t*u)/s
    g = (s+t*D)/(1-t**2)

    def equation(d, p, q, a):
        return ((d*p**2-p*q*s+(a-d)*s**2)*t**2
                + (-2*d*p*q+(p**2+q**2)*s-s**3)*t
                + d*q**2-p*q*s-a*s**2)

    assert cancel((D*x**2-u*x+t*(x**2-1)*g-k)*s**2*(1-t**2)
                  - equation(D, u, w, k)) == 0
    U0, W, A = u, w, k
    f, h = equation(D, U0, W, A), equation(D, M, N, B)
    res = resultant(f, h, t)
    reduced = Poly(res, s).exquo(Poly(s**2-D**2, s))
    assert reduced.degree() == 8 and (reduced.LC()+(A-B)**2).expand() == 0
    assert (reduced.nth(0)+D**2*(M*W-N*U0)**4).expand() == 0
    assert all(reduced.nth(i) == 0 for i in (1, 3, 5, 7))

    for values in [(8, 3, 17, 13, 9, 2, 1), (-13, 2, -11, -15, -11, 11, -1)]:
        sub = dict(zip(data, values))
        d, p, q, a, b, m, n = values
        assert d*p*(m*q-n*p)*(a-b) != 0
        assert resultant(d*p*p*z*z+p*q*z+a-d, d*m*m*z*z+m*n*z+b-d, z)
        first, second = f.subs(sub), h.subs(sub)
        for sign in (-1, 1):
            rows = []
            for i, j, l in [(p, q, a), (m, n, b)]:
                y = Rational(j-sign*i, -sign*d)
                rows.append([l-d*y**2+i*y, sign*(y**2-1)])
            assert Matrix(rows).det() != 0
            quotients = [Poly(poly.subs(s, sign*d), t).exquo(Poly(t+sign, t))
                         for poly in (first, second)]
            assert quotients[0].resultant(quotients[1]) != 0
        r = reduced.as_expr().subs(sub)
        assert r.subs(s, d) != 0 and gcd(r, r.diff(s)).is_number
        f2, f1, f0 = Poly(first, t).all_coeffs()
        g2, g1, g0 = Poly(second, t).all_coeffs()
        den = f2*g1-g2*f1
        assert gcd(r, den*first.subs(t, 1)*first.subs(t, -1)).is_number
        if d == 8:
            assert r == -16*s**8-103*s**6-66947*s**4-2359255*s**2-59105344
            # Independent direct elimination from the seven normalized equations.
            from sympy import QQ, groebner
            aa, bb, dd, ee, ff, gg, hh = symbols("a b d e f g h")
            polys = [hh-dd*gg-8, aa*hh-ff-3, aa*gg-dd*ff-17,
                     aa*ff-dd*gg-13, bb*ee-dd*gg-9, bb*hh-ee-2,
                     bb*gg-dd*ee-1, s-gg+dd*hh]
            gb = groebner(polys, aa, bb, dd, ee, ff, gg, hh, s,
                          order="grevlex", domain=QQ).fglm("lex")
            assert gb[-1] == -r/16
            assert [p.LM().exponents for p in gb.polys[:-1]] == [
                tuple(eye(8)[i, :]) for i in range(7)]
        else:
            # Generated by (1,2,1,3,5,6,7,8) before elimination.
            assert r.subs(s, -17) == 0
            assert ((g2*f0-f2*g0)/den).subs(s, -17) == 3
    print("Quartic elimination and open real obstruction passed")


class InfiniteFibre(ValueError):
    """The finite elimination needs a different solver."""


def finite_points(polys, variables):
    """Parametrize a finite rational system, ignoring multiplicities."""
    from itertools import count
    from sympy import QQ, Poly, Symbol, groebner
    s = Symbol("s")

    def basis_for(equations):
        return groebner(equations, *variables, domain=QQ, order="grevlex")

    gb = basis_for(polys)
    if list(gb) == [1]:
        return None
    if not gb.is_zero_dimensional:
        raise InfiniteFibre("Positive-dimensional normalized fibre")

    # Fast path when the first coordinate choice already separates.
    def separate(equations, form):
        lex = groebner(list(equations)+[s-form], *variables, s,
                       domain=QQ, order="grevlex").fglm("lex")
        if len(lex) == len(variables)+1 and all(
                not (x-p).free_symbols-{s} for x, p in zip(variables, lex)):
            return (Poly(lex[-1], s, domain=QQ).sqf_part(),
                    [Poly(x-p, s, domain=QQ) for x, p in zip(variables, lex)])

    first = separate(gb, sum(2**j*x for j, x in enumerate(variables)))
    if first:
        return first

    # Remove nilpotents. A squarefree univariate equation for each
    # coordinate makes the quotient a quotient of a product of fields.
    reduced = []
    for x in variables:
        order = [y for y in variables if y != x]+[x]
        lex = groebner(list(gb), *order, domain=QQ, order="grevlex").fglm("lex")
        reduced.append(Poly(lex[-1], x, domain=QQ).sqf_part().as_expr())
    radical = basis_for(list(gb)+reduced)

    # Two distinct points coincide under only finitely many such forms.
    for seed in count(2):
        points = separate(radical, sum(seed**j*x for j, x in enumerate(variables)))
        if points:
            return points


def normalized_branches(even):
    """Cover each reciprocal scaling orbit exactly once."""
    from sympy import Poly, QQ, symbols
    a, b, c, d, e, f, g, h = symbols("a b c d e f g h")
    equations = [c*h-d*g, a*h-c*f, a*g-d*f, a*f-d*g,
                 b*e-d*g, b*h-c*e, b*g-d*e]
    if not any(even):
        raise ValueError("Zero even output has a positive-dimensional fibre")
    fixed = {}
    for pivot in (c, a, b, d):
        fixed[pivot] = 1
        variables = [x for x in (a, b, c, d, e, f, g, h) if x not in fixed]
        points = finite_points([p.subs(fixed)-y for p, y in zip(equations, even)],
                               variables)
        if points is not None:
            poly, coords = points
            values = dict(zip(variables, coords))
            values.update({x: Poly(y, poly.gen, domain=QQ) for x, y in fixed.items()})
            yield poly, [values[x] for x in (a, b, c, d, e, f, g, h)]
        fixed[pivot] = 0


def odd_blocks():
    """Coefficient matrices of the odd pencil in a,b,c,d,e,f,g,h order."""
    projected = [((m+J*m*J)/2-trace(J*m)*J/4).expand() for m in basis()]
    shell = [projected[j] for j in (0, 3, 4, 6, 7, 8)]+[I*J]
    for mode in (U, V, U*V**2, U**2*V):
        for z in (mode-mode.H, I*(mode+mode.H)):
            cols = [coords(derivative(m, z)) for m in shell]
            yield Matrix.hstack(*cols)[[0, 1, 3, 4, 5, 7, 8, 11], :]


def scale_counts(poly, field, factor, intervals):
    """Distinct nonzero complex roots and positive roots at each real embedding."""
    from sympy import Poly, QQ
    p = poly.sqf_part()
    if not p.get((0,), field.zero):
        p = p.exquo(p.ring.gens[0])
    chain = [p]
    if p.degree():
        chain.append(p.diff(0))
        while True:
            rem = chain[-2].rem(chain[-1])
            if not rem:
                break
            chain.append(-rem)

    def variations(values, interval):
        signs = []
        for val in values:
            if not val:
                continue
            if field == QQ:
                signs.append(val > 0)
                continue
            # The nonzero representative has degree below the minimal
            # polynomial, hence cannot vanish at the isolated root.
            rep = Poly.from_list(val.to_list(), factor.gen, domain=QQ)
            lo, hi = interval
            while rep.count_roots(lo, hi):
                lo, hi = factor.refine_root(lo, hi, steps=8)
            signs.append(rep.eval(lo) > 0)
        return sum(a != b for a, b in zip(signs, signs[1:]))

    left = [q.get((0,), field.zero) for q in chain]
    right = [q.LC for q in chain]
    return [p.degree()]+[variations(left, i)-variations(right, i) for i in intervals]


def split_system(equations, variables):
    from sympy import factor_list, groebner, QQ
    gb = groebner(equations, *variables, order="grevlex", domain=QQ)
    if list(gb) == [1]:
        return
    for p in gb:
        factors = factor_list(p)[1]
        if len(factors) > 1 or factors[0][1] > 1:
            for factor, _ in factors:
                yield from split_system(list(gb)+[factor], variables)
            return
    yield list(gb)


def family_decision(even, odd, timeout_ms=10000):
    """Exact feasibility on the original stream coordinates, without scaling."""
    from sympy import symbols
    variables = symbols("a b c d e f g h z0:7")
    a, b, c, d, e, f, g, h = variables[:8]
    components = [c*h-d*g, a*h-c*f, a*g-d*f, a*f-d*g,
                  b*e-d*g, b*h-c*e, b*g-d*e]
    linear = sum((x*m for x, m in zip(variables, odd_blocks())), zeros(8, 7))
    components.extend(linear*Matrix(variables[8:]))
    equations = [p-y for p, y in zip(components, (*even, *odd))]
    pending = None
    complex_ok = False
    for part in split_system(equations[:7], variables[:8]):
        try:
            real, exists = solve_part(part+equations[7:], variables, timeout_ms)
        except TimeoutError as exc:
            pending = exc
            continue
        if real:
            return True, True
        complex_ok |= exists
    if pending is not None:
        raise pending
    return False, complex_ok


def solve_part(equations, variables, timeout_ms):
    from sympy import Poly, QQ, groebner
    try:
        import z3
    except ImportError as exc:
        raise RuntimeError("This fibre requires z3-solver (tested with 4.13.4.0)") from exc

    solver = z3.SolverFor("QF_NRA")
    solver.set(timeout=timeout_ms)
    unknowns = [z3.Real(str(x)) for x in variables]
    for equation in equations:
        value = z3.RealVal(0)
        for powers, coefficient in Poly(equation, *variables, domain=QQ).terms():
            term = z3.RealVal(str(coefficient))
            for var, power in zip(unknowns, powers):
                if power:
                    term *= var if power == 1 else var**power
            value += term
        solver.add(value == 0)
    verdict = solver.check()
    if verdict == z3.sat:
        return True, True
    if verdict != z3.unsat:
        raise TimeoutError("Real feasibility undecided: "+solver.reason_unknown())
    gb = groebner(equations, *variables, order="grevlex", domain=QQ)
    return False, list(gb) != [1]


def axis_constraints(o, v, w):
    """Left kernel conditions for the four open pieces and two seams."""
    a, b, c, d, e, f, g, h = o
    return (
        [v*a+d+g-w*h, c-f-w*a+v*h],
        [v*e-(1+w)*c-(1-w)*f, v*(h-e)+2*(1+w)*c],
        [2*(v+w)*d-a+b, 2*(v-w)*g-a-b],
        [v*(c+f)+e-w*b, v*(g-d)-b+w*e],
        [c+f-v*e, v*a+d+g, 2*c+v*(h-e)],
        [2*v*d-a+b, v*(c+f)+e, 2*v*g-a-b],
    )


def u_axis(u, odd):
    from sympy import linsolve, symbols
    v, w = symbols("v w")
    complex_hit = False
    for i, equations in enumerate(axis_constraints(odd, v, w)):
        for scale, free in linsolve(equations, (v, w)):
            if scale == 0 or (i < 4 and free == 0):
                continue
            complex_hit = True
            if scale.free_symbols or scale*u > 0:
                return True, True
    return False, complex_hit


def axis_checks():
    from sympy import groebner, symbols
    x = symbols("a b c d e f g h")
    a, b, c, d, e, f, g, h = x
    eq = [c*h-d*g, a*h-c*f-1, a*g-d*f, a*f-d*g, b*e-d*g, b*h-c*e, b*g-d*e]
    for fix, expected in [({c: 1}, [a, b*g, d, e, f+1, h]),
                          ({c: 0, a: 1}, [b, d*e, f, g, h-1])]:
        assert list(groebner([p.subs(fix) for p in eq], *x)) == expected

    v, w = symbols("v w")
    a, b, c, d, e, f, g, h = odd_blocks()
    # Row and column indices of a full rank minor, then left kernel pivots.
    data = [
        (c-v*f+w*b, "012345", "012456", -1024*v**2*w, [3, 2]),
        (c-v*f+w*g, "012356", "123456", 1024*v**4*w, [4, 7]),
        (a+v*h+w*d, "234567", "123456", 1024*v*w, [0, 1]),
        (a+v*h+w*e, "012347", "012456", 1024*v**4*w, [2, 6]),
        (c-v*f, "01234", "01234", -64*v**2, [5, 3, 7]),
        (a+v*h, "01247", "01234", -128*v**4, [0, 2, 1]),
    ]
    for (p, rows, cols, det, pivots), forms in zip(data, axis_constraints(x, v, w), strict=True):
        minor = p.extract(list(map(int, rows)), list(map(int, cols)))
        assert minor.det(method="domain-ge").expand() == det
        left = Matrix(forms).jacobian(x)
        assert (left*p).expand().is_zero_matrix
        assert left[:, pivots].det() in (2, 2*v, 1, v, v**2)

    even = [0, 1, 0, 0, 0, 0, 0]
    hit = [2, -1, 3, 1, 5, 1, -1, 4]
    assert (2*a+h+2*d).row_join(Matrix(hit)).rank() == 6
    assert decide_torus(even, hit) == (True, True)
    gap = [0, 0, 1, 1, 0, 0, 1, 1]
    assert decide_torus(even, gap) == (False, True)
    assert decide_torus([0, -3, 0, 0, 0, 0, 0], gap) == (True, True)
    assert decide_torus(even, [0, 0, 1, 1, 1, 1, 1, 0]) == (False, False)
    print("U-axis chart, rank and attainability certificates passed")


def clock_odd(o):
    a, b, c, d, e, f, g, h = o
    return [a, b, d, -c, -e, -g, f, -h]


def shift_odd(o):
    a, b, c, d, e, f, g, h = o
    return [-b, a, -f, g, -h, -c, d, e]


def fourier_odd(o):
    from sympy import S
    a, b, c, d, e, f, g, h = o
    return [d+g, f-c, (b-e)*S.Half, (a+h)*S.Half,
            -c-f, -(b+e)*S.Half, (a-h)*S.Half, g-d]


def flat_axis(odd):
    """Existence with c = 0 for either sign of nonzero A."""
    a, b, _, _, e, _, _, h = odd
    return (a == 0 or e == 0) and (b != 0 or h != 0 or a == e == 0)


def axis_minors(p, odd, t, v):
    """Remove the common factor of a six-column exterior product."""
    from itertools import combinations
    from sympy import Poly, gcd_list
    q = p[:, [0, 1, 2, 3, 4, 6]]
    minors = {rows: q[rows, :].det(method="domain-ge")
              for rows in combinations(range(8), 6)}
    common = Poly(gcd_list(list(minors.values())), t, v)
    reduced = {k: Poly(m, t, v).exquo(common).as_expr() for k, m in minors.items()}
    equations = []
    for rows in combinations(range(8), 7):
        equations.append(sum((-1)**k*odd[row]*reduced[rows[:k]+rows[k+1:]]
                             for k, row in enumerate(rows)).expand())
    return equations, reduced


def signed_points(equations, t, v, value):
    """Keep the nonzero scales and test the sign at each real root."""
    points = finite_points(equations, (t, v))
    if points is None:
        return False, False
    poly, (x, y) = points
    sign = (value*y*(x*x-1)).rem(poly)
    poly = poly.exquo(poly.gcd(sign))
    for (lo, hi), _ in poly.intervals():
        while sign.count_roots(lo, hi):
            lo, hi = poly.refine_root(lo, hi, steps=8)
        if sign.eval(lo) > 0:
            return True, True
    return False, poly.degree() > 0


def curve_hit(f, t, v, value):
    """Real point on an irreducible curve with value*v*(t**2-1) > 0."""
    from sympy import Poly, QQ, oo, resultant
    p = Poly(f, v)
    if p.degree() == 0:
        return bool(Poly(f, t).count_roots(-oo, oo))
    # At a simple v-root the implicit function theorem gives an open
    # interval of t-values. Check multiple roots separately, even acnodes.
    derivative = f.diff(v)
    boundary = (t*t-1)*p.LC()*p.eval(0)*resultant(f, derivative, v)
    cuts = Poly(boundary, t, domain=QQ).sqf_part()
    intervals = [pair for pair, _ in cuts.intervals()]
    samples = [intervals[0][0]-1, intervals[-1][1]+1]
    for (a, b), (c, d) in zip(intervals, intervals[1:]):
        while b >= c:
            if a < b:
                a, b = cuts.refine_root(a, b, steps=4)
            if c < d:
                c, d = cuts.refine_root(c, d, steps=4)
        samples.append((b+c)/2)
    for x in samples:
        bounds = (0, oo) if value*(x*x-1) > 0 else (-oo, 0)
        if Poly(f.subs(t, x), v).count_roots(*bounds):
            return True
    return signed_points([f, derivative], t, v, value)[0]


def signed_plane(equations, t, v, value):
    """Separate common curves from the zero-dimensional remainder."""
    from functools import reduce
    from sympy import Poly, QQ
    polys = [Poly(p, t, v, domain=QQ) for p in equations if p != 0]
    if not polys:
        return True, True
    common = reduce(Poly.gcd, polys)
    exists = False
    scale = Poly(v*(t*t-1), t, v, domain=QQ)
    for factor, _ in common.factor_list()[1]:
        if scale.rem(factor).is_zero:
            continue
        exists = True
        if curve_hit(factor.as_expr(), t, v, value):
            return True, True
    rest = [p.exquo(common).as_expr() for p in polys]
    real, hit = signed_points(rest, t, v, value)
    return real, exists or hit


def curved_axis(value, odd):
    from sympy import symbols
    a, b, c, d, e, f, g, h = odd_blocks()
    t, v = symbols("t v")
    exists = False
    for i in (1, -1):
        for j in (1, -1):
            p = t*a+i*b+c+j*d+v*(i*e+t*f+j*g+h)
            equations, _ = axis_minors(p, odd, t, v)
            real, hit = signed_plane(equations, t, v, value)
            if real:
                return True, True
            exists |= hit
    return False, exists


def single_axis(index, value, odd):
    """Decide all seven nonzero coordinate axes."""
    if index in (5, 6):  # M,N -> -U,-W
        index -= 4
        value, odd = -value, shift_odd(odd)
    if index == 2:  # W -> U
        index, odd = 1, clock_odd(odd)
    if index == 1:
        return u_axis(value, odd)
    if index == 4:  # B -> -A
        index, value, odd = 3, -value, shift_odd(odd)
    if index == 0:  # D -> -A
        index, value, odd = 3, -value, fourier_odd(odd)
    if index == 3:
        if flat_axis(odd):
            return True, True
        _, b, c, d, e, f, g, h = odd
        if b == e == h == 0 and any(d == j*c and g == -j*f for j in (1, -1)):
            return True, True
        return curved_axis(value, odd)
    raise ValueError("Invalid axis")


def symmetry_checks():
    modes = [m for t in (U, V, U*V**2, U**2*V) for m in (t-t.H, I*(t+t.H))]
    pairs = [(2, 7), (0, 7), (0, 6), (0, 5), (1, 4), (1, 7), (1, 6)]
    even = [4*comm(modes[i], modes[j]) for i, j in pairs]
    for s, action, images in [
        (U, clock_odd, [-even[2], even[1], -even[3], -even[4], -even[6], even[5]]),
        (V, shift_odd, [even[5], even[6], -even[4], -even[3], -even[1], -even[2]]),
    ]:
        for m in basis():
            assert (lap(s*m*s.H)-s*lap(m)*s.H).expand().is_zero_matrix
        for m, image in zip(even[1:], images, strict=True):
            assert (s*m*s.H-image).expand().is_zero_matrix
        rows = [0, 1, 3, 4, 5, 7, 8, 11]
        for m in modes:
            assert list(coords((s*m*s.H).expand())[rows, 0]) == action(coords(m)[rows, 0])

    gap = Matrix([0, 0, 1, 1, 0, 0, 1, 1])
    for s, index, sign in [(U.H, 2, 1), (V.H, 5, -1), (V.H*U.H, 6, -1)]:
        mat = Matrix.hstack(*(coords(m)[rows, 0] for m in modes))
        m = sum((z*t for z, t in zip(mat.inv()*gap, modes)), zeros(4))
        odd = list(coords((s*m*s.H).expand())[rows, 0])
        assert decide_torus(list(sign*eye(7)[:, index]), odd) == (False, True)
    print("Clock and shift symmetry checks passed")


def algebraic_axis_checks():
    from sympy import Poly, Rational, symbols
    v, t = symbols("v t")
    s = Poly(2*v**6-v**4-28*v**2-9, v)
    r = (-2*v**5+3*v**3+29*v)/12
    assert s.count_roots(2, Rational(51, 25)) == 1
    assert s.count_roots(-Rational(51, 25), -2) == 1
    assert Poly(v*(r*r-1), v).rem(s).as_expr() == v**5/6+v**3/12-11*v/4
    a, b, c, d, e, f, g, h = odd_blocks()
    for j in (1, -1):
        p = t*a+b+c+j*d+v*(e+t*f+j*g+h)
        q = p[:, [0, 1, 2, 3, 4, 6]]
        det = q[:6, :].det(method="domain-ge").subs(t, j*r)
        assert Poly(det, v).gcd(s).degree() == 0
        z = eye(8)
        for o in [z[:, 0], z[:, 2]+j*z[:, 3], z[:, 5]-j*z[:, 6]]:
            for row in (6, 7):
                m = q.row_join(o)[[0, 1, 2, 3, 4, 5, row], :]
                assert Poly(m.det(method="domain-ge").subs(t, j*r), v).rem(s).is_zero
            assert decide_torus(list(eye(7)[:, 3]), list(o)) == (True, True)
            assert decide_torus(list(-eye(7)[:, 4]), shift_odd(o)) == (True, True)
    print("A and B algebraic subspace certificates passed")


def remaining_axis_checks():
    from itertools import combinations
    from sympy import Poly, QQ, Rational, groebner, symbols
    fourier = Matrix(4, 4, lambda i, j: I**(i*j)/2)
    assert fourier*fourier.H == eye(4)
    for m in basis():
        assert (lap(fourier*m*fourier.H)-fourier*lap(m)*fourier.H).expand().is_zero_matrix
    modes = [m for q in (U, V, U*V**2, U**2*V) for m in (q-q.H, I*(q+q.H))]
    assert (fourier*comm(modes[2], modes[7])*fourier.H+comm(modes[0], modes[5])).expand().is_zero_matrix
    rows = [0, 1, 3, 4, 5, 7, 8, 11]
    for m in modes:
        assert list(coords((fourier*m*fourier.H).expand())[rows, 0]) == fourier_odd(coords(m)[rows, 0])

    a, b, c, d, e, f, g, h = odd_blocks()
    t, v, z = symbols("t v z")
    target = Matrix([1, 0, 0, 0, 1, 0, 0, 0])
    for p, form in [(a+v*f+t*b, [0, 3*t, 0, 0, 2*v, 0, 0, t*v]),
                    (a+v*f+t*e, [-2*v, -t, 0, 0, 0, 0, 0, t*v])]:
        assert (Matrix([form])*p).expand().is_zero_matrix
        assert (p.extract([1, 2, 3, 5, 6, 7], range(1, 7)).det(method="domain-ge")
                - 2048*v*(t*t-v*v-1)**2).expand() == 0

    octic = Poly(v**8+4*v**7-8*v**6-4*v**5-26*v**4+44*v**3-8*v**2-12*v+9, v)
    r = (2*v**7+11*v**6-4*v**5-32*v**4-64*v**3+19*v**2+134*v-66)/72
    sign = Poly(v*(r*r-1), v)
    roots = octic.intervals(eps=Rational(1, 100000))
    assert len(roots) == 4
    for (lo, hi), _ in roots:
        assert not sign.count_roots(lo, hi) and sign.eval(lo) < 0
    for i in (1, -1):
        for j in (1, -1):
            p = t*a+i*b+c+j*d+v*(i*e+t*f+j*g+h)
            assert all(p[k, :].det(method="domain-ge") == 0 for k in combinations(range(8), 7))
            _, reduced = axis_minors(p, target, t, v)
            assert list(groebner([*reduced.values(), z*(t*t-1)-1], z, t, v, domain=QQ)) == [1]
            # Independent elimination using two unreduced column sets.
            rank_test = [z*(t*t-1)-1]
            equations = [z*v*(t*t-1)-1]
            for cols in [(0, 1, 2, 3, 4, 6), (0, 1, 3, 4, 5, 6)]:
                rank_test.extend(p.extract(k, cols).det(method="domain-ge")
                                 for k in combinations(range(8), 6))
                m = p[:, cols].row_join(target)
                equations.extend(m[k, :].det(method="domain-ge") for k in combinations(range(8), 7))
            assert list(groebner(rank_test, z, t, v, domain=QQ)) == [1]
            gb = groebner(equations, z, t, v, order="grevlex", domain=QQ).fglm("lex")
            assert len(gb) == 3 and gb[-1] == octic.as_expr()
            assert (gb[1]-t+i*j*r).expand() == 0 and gb[0].diff(z) == 1

    assert decide_torus(list(eye(7)[:, 3]), list(target)) == (False, True)
    assert decide_torus(list(-eye(7)[:, 3]), list(target)) == (True, True)
    assert decide_torus(list(eye(7)[:, 0]), [0]*8) == (True, True)
    assert flat_axis([0, 1, 2, 0, 1, 0, 0, 0])
    print("Fourier transport, reduced minors and independent octic checks passed")


def curve_checks():
    from sympy import Poly, QQ, groebner, oo, symbols
    t, v = symbols("t v")

    def test(*eq):
        return signed_plane(eq, t, v, 1)

    assert test(0, 0) == (True, True)
    assert test(v*(t*t-1)**2) == (False, False)
    assert test(t*t-2) == (True, True)
    assert test(t*t+1) == (False, True)
    assert test((v+1)**2+t*t) == (True, True)  # isolated real point
    assert test((v-1)**2+t*t) == (False, True)
    assert test((v-t*t+1)**2) == (True, True)
    assert test(v+t*t-1) == (False, True)
    assert test((v+t*t-1)*t, (v+t*t-1)*(v+2)) == (True, True)
    assert test(v*(t-1), (t-1)*(v-1)) == (False, False)
    # A positive-dimensional component t=±1 occurs in the actual pencil.
    odd = [1, 1, 0, 0, 1, 0, 0, -1]
    assert decide_torus([0, 0, 0, 1, 0, 0, 0], odd) == (False, True)
    assert decide_torus([0, 0, 0, -1, 0, 0, 0], odd) == (True, True)
    # Independently exclude zero scale with an inverse variable.
    z = symbols("z")
    a, b, c, d, e, f, g, h = odd_blocks()
    for i in (1, -1):
        for j in (1, -1):
            p = t*a+i*b+c+j*d+v*(i*e+t*f+j*g+h)
            eq, _ = axis_minors(p, odd, t, v)
            gb = groebner(eq+[z*v*(t*t-1)-1], t, v, z, order="grevlex", domain=QQ)
            elimination = gb.fglm("lex")[-1]
            assert Poly(elimination, z).count_roots(0, oo) == 0
            if (i, j) == (1, -1):
                q = p.subs({t: 2, v: -1})
                assert q.rank() == q.row_join(Matrix(odd)).rank() == 6
    print("Curve, isolated point and forbidden scale checks passed")


def family_checks():
    from sympy import Rational, symbols
    x = symbols("x")
    assert solve_part([x**2+Rational(1, 2)], [x], 10000) == (False, True)
    assert solve_part([x, x-1], [x], 10000) == (False, False)
    # Compare with the independently proved missed limit on the finite slice.
    assert family_decision([1, 0, 0, 0, 0, 1, -1],
                           [0, 1, 0, 0, 0, 0, 0, 0]) == (False, False)
    even = [0, 1, 0, 0, 0, 0, 0]
    assert family_decision(even, range(8)) == decide_torus(even, range(8)) == (True, True)
    # Independent real stream with c=1 and f=-1.
    seed = V-I*U*V**2
    target = direct(seed-seed.H+I*(U**2+2*J))
    odd = list(coords(((target-J*target*J)/2).expand())[[0, 1, 3, 4, 5, 7, 8, 11], 0])
    assert any(odd) and family_decision(even, odd) == decide_torus(even, odd) == (True, True)
    print("Positive-dimensional fallback and independent finite tests passed")


def decide_torus(even, odd, *, families=False, timeout_ms=10000):
    """Return (real, complex) attainability for rational coordinates on supported charts."""
    from sympy import sympify
    if len(even) != 7 or len(odd) != 8 or any(
            sympify(x).is_Rational is not True for x in (*even, *odd)):
        raise ValueError("Expected seven and eight exact rational coordinates")
    if not any(even):
        return True, True  # One weight-two stream plus an even correction.
    support = [i for i, value in enumerate(even) if value]
    if len(support) == 1:
        index = support[0]
        return single_axis(index, even[index], odd)
    try:
        charts = list(normalized_branches(even))
    except InfiniteFibre:
        if not families:
            raise
        return family_decision(even, odd, timeout_ms)
    return _decide_charts(charts, odd)


def _decide_charts(charts, odd):
    from sympy import QQ, Symbol
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.matrices.normalforms import invariant_factors
    blocks = list(odd_blocks())
    real = complex_ok = False
    branches = ((factor, coordinates)
                for poly, coordinates in charts
                for factor, _ in poly.factor_list()[1])
    for factor, coordinates in branches:
        intervals = [i for i, _ in factor.intervals()]
        field = QQ if factor.degree() == 1 else QQ.alg_field_from_poly(factor)
        ring = field[Symbol("v")]
        v = ring.gens[0]
        values = []
        for coord in coordinates:
            rem = coord.rem(factor)
            values.append(field.convert(rem.eval(0)) if field == QQ else
                          field.new(rem.rep.to_list()))
        columns = []
        for j in range(7):
            col = []
            for i in range(8):
                entry = ring.zero
                for k, block in enumerate(blocks):
                    scalar = values[k]*field.convert(block[i, j])
                    entry += (ring.one if k < 4 else v)*scalar
                col.append(entry)
            columns.append(col)

        def profile(cols):
            matrix = DomainMatrix([list(row) for row in zip(*cols)], (8, len(cols)), ring)
            rank = 0
            drops = [0]*(1+len(intervals))
            for p in invariant_factors(matrix):
                if p:
                    rank += 1
                    counts = scale_counts(p, field, factor, intervals)
                    drops = [a+b for a, b in zip(drops, counts)]
            return rank, drops

        rank, base = profile(columns)
        aug, total = profile(columns+[[ring.convert(y) for y in odd]])
        hits = [rank == aug or b > a for a, b in zip(base, total)]
        complex_ok |= hits[0]
        real |= any(hits[1:])
    return real, complex_ok


def finite_charts():
    from sympy import symbols
    x, y = symbols("x y")
    # Two multiple points collide under x+2y. The next form separates them.
    p, values = finite_points([(y*y-1)**2, (x+2*y)**2], [x, y])
    assert p.degree() == 2 and p.is_sqf
    assert (values[0]+2*values[1]).rem(p).is_zero
    assert (values[1]**2-1).rem(p).is_zero
    even = (-28, 16, -10, -16, -13, 24, 1)
    charts = list(normalized_branches(even))
    assert [p.degree() for p, _ in charts] == [7, 1]
    assert charts[1][1][2].is_zero
    seed = (2+3*I)*U+4*I*V+(5+6*I)*U*V**2+(7+8*I)*U**2*V
    out = direct(seed-seed.H+I*(U**2+2*J))
    odd = list(coords(((out-J*out*J)/2).expand())[[0, 1, 3, 4, 5, 7, 8, 11], 0])
    assert odd == [80, 96, 208, -28, -144, 16, -28, 96]
    assert _decide_charts(charts[:1], odd) == (False, False)
    assert _decide_charts(charts[1:], odd) == (True, True)
    assert decide_torus(even, odd) == (True, True)
    assert decide_torus((1, 0, 0, 0, 0, 1, -1), [0, 1, 0, 0, 0, 0, 0, 0]) == (False, False)
    print("Finite chart tests passed")


def all_branches():
    from sympy import Poly, QQ, symbols
    s, v = symbols("s v")
    factor = Poly(s**2-2, s, domain=QQ)
    field = QQ.alg_field_from_poly(factor)
    t = field[v].gens[0]
    intervals = [i for i, _ in factor.intervals()]
    assert scale_counts(t*(t-field.unit)**2, field, factor, intervals) == [1, 0, 1]
    assert scale_counts(t**2-field.unit, field, factor, intervals) == [2, 0, 1]
    assert decide_torus((8, 3, 17, 13, 9, 2, 1), [0]*8) == (False, True)
    even = (-13, 2, -11, -15, -11, 11, -1)
    assert decide_torus(even, range(8)) == (False, False)
    # A target generated directly in the clock basis, including an even input.
    seed = (1+2*I)*U+(1+3*I)*V+(5+6*I)*U*V**2+(7+8*I)*U**2*V
    target = direct(seed-seed.H+I*(U**2+2*J))
    odd = coords(((target-J*target*J)/2).expand())[[0, 1, 3, 4, 5, 7, 8, 11], 0]
    assert list(odd) == [80, 96, 180, -48, -96, -12, -8, 48]
    assert decide_torus(even, list(odd)) == (True, True)
    assert decide_torus([-z for z in even], list(-odd)) == (False, True)
    for values in ([1, 1, 0, 0, 0, 0, 0], [0.1]*7):
        try:
            decide_torus(values, [1]*8)
        except ValueError:
            continue
        raise AssertionError("Unsupported input should not return a decision")
    print("All-branch tests passed")


def purely_odd():
    """Verify the simple-spectrum construction for zero even output."""
    from sympy import symbols
    modes = [m for z in (U, V, U*V**2, U**2*V)
             for m in (z-z.H, I*(z+z.H))]
    assert Matrix(8, 8, lambda i, j: -trace(modes[i]*modes[j])) == 8*eye(8)
    a, b, c, d = symbols("a b c d", real=True)
    x = sum((t*m for t, m in zip((a, b, c, d), modes)), zeros(4))
    assert (x.det()-16*(a*a*b*b+c*c*d*d)).expand() == 0
    gap = (a*a-b*b)**2+(c*c-d*d)**2+2*(a*a+b*b)*(c*c+d*d)
    assert (trace(x**4)-trace(x*x)**2/4-16*gap).expand() == 0
    cubic = Matrix([a*b*b, b*a*a, c*d*d, d*c*c, a*c*d, b*c*d, a*b*c, a*b*d])
    linear = Matrix([a, b, c, d, 0, 0, 0, 0])
    actual = Matrix([-trace(x**3*m)/32 for m in modes])
    assert (actual-cubic+(a*a+b*b+c*c+d*d)*linear).expand() == zeros(8, 1)

    even = [((m+J*m*J)/2).expand() for m in basis()]
    even = [even[i] for i in Matrix.hstack(*(coords(m) for m in even)).rref()[1]]
    assert len(even) == 7
    cases = [
        ((1, 2, 0, 0), (0, 0, 0, 0, 1, 2, 3, 4)),
        ((0, 0, 1, 2), (3, 0, 0, 0, -1, 2, 3, 4)),
        ((1, 3, -1, 2), (1, 0, 1, 0, 1, 0, 1, 0)),
        ((1, -1, 1, -1), (1, 1, 1, 1, 0, 0, 0, 0)),
    ]
    for values, weights in cases:
        u = x.subs(dict(zip((a, b, c, d), values)))
        target = sum((t*m for t, m in zip(weights, modes)), zeros(4))
        system = Matrix.hstack(*(coords(derivative(u, z)) for z in even))
        assert system.rank() == 6
        solution, params = system.gauss_jordan_solve(coords(target))
        solution = solution.subs(dict.fromkeys(params, 0))
        stream = u+sum((t*m for t, m in zip(solution, even)), zeros(4))
        assert direct(stream) == target
    assert decide_torus([0]*7, range(8)) == (True, True)
    assert decide_torus([0]*7, [0]*8) == (True, True)
    print("Purely odd: spectral identities and four exact real inverses passed")


def main():
    assert J.H == J and J**2 == eye(4)
    assert Matrix.hstack(*(coords(h) for h in basis())) == eye(15)
    coords(P)
    for a in range(4):
        for b in range(4):
            e = U**a * V**b
            assert J*e*J == (-1)**(a+b)*e
            assert lap(e) == stencil(e)
            if (a+b) % 2 == 0 and (a, b) not in ((0, 0), (2, 2)):
                assert lap(e) == 4*e
    for h in basis():
        assert (direct(P+h)-direct(P-h)).expand() == 2*derivative(P, h)
    linear = Matrix.hstack(*(coords(lap(h)) for h in basis()))
    jac = matrix(P)
    minor = jac[:14, :14].det(method="bareiss")
    assert minor == 3298534883328
    assert jac.rank() == (jac * linear.inv()).rank() == 14
    print("Stream minor:", minor, "  Stream and vorticity ranks: 14")

    d = lap(P)-4*P
    r = ((d-J*d*J)/2).expand()
    h = (I*(r**2-trace(r**2)*eye(4)/4)).expand()
    assert h != zeros(4) and jac*coords(h) == zeros(15, 1)
    assert lap(h) == 4*h and comm(h, d).expand() == zeros(4)
    assert field(P+h) == field(P) == field(P-h)
    print("Nonzero fibre direction:", list(coords(h)))

    # Normal to the differential image, in the real coordinate dual.
    z = Matrix([3, 4, 3, 0, 2, 4, 0, 0, 2, 0, 2, -4, -2, 0, 2])
    assert jac.T*z == zeros(15, 1)
    polar = Matrix.vstack(*(z.T*matrix(v) for v in basis()))
    assert polar == polar.T
    kernel = Matrix.hstack(coords(P), coords(h))
    assert kernel.rank() == 2 and polar*kernel == zeros(15, 2)
    minor = polar[:13, :13].det(method="bareiss")
    assert minor == -59373627899904
    assert polar.rank() == 13
    # Independently verify every coefficient of the binary restriction.
    from sympy import symbols
    a, b = symbols("a b", real=True)
    assert direct(P) != zeros(4)
    assert (direct(a*P+b*h)-a**2*direct(P)).expand() == zeros(4)
    print("Normal polar minor:", minor, "  Rank: 13, binary restriction passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable certificate checks")
    from argparse import ArgumentParser
    parser = ArgumentParser()
    parser.add_argument("--families", action="store_true", help="also test Z3 fallback")
    args = parser.parse_args()
    main()
    ray()
    quartic()
    all_branches()
    finite_charts()
    purely_odd()
    axis_checks()
    symmetry_checks()
    algebraic_axis_checks()
    remaining_axis_checks()
    curve_checks()
    if args.families:
        family_checks()
