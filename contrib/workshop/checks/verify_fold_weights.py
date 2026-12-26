"""Exact checks for FOLD_WINDOW_WEIGHTS.md. Python 3.10+, standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import lcm


def check_convolution(tones):
    # Half-period shifts in turns. Represent every atom on a common grid.
    gaps = sorted({a-b for a in tones for b in tones if a > b})
    grid = lcm(*(2*g for g in gaps))
    atoms = Counter({0: 1})
    for g in gaps:
        shift = grid//(2*g)
        atoms += Counter({x+shift: mass for x, mass in atoms.items()})
    assert sum(atoms.values()) == 2**len(gaps)
    assert Q(max(atoms), grid) == sum(Q(1, 2*g) for g in gaps)
    for g in gaps:
        phases = Counter()
        for x, mass in atoms.items():
            phases[g*x % grid] += mass
        assert all(phases[(r+grid//2) % grid] == m for r, m in phases.items())
    return len(gaps)


def check_arc(n):
    # Laurent polynomials in u = exp(i*pi/n), reduced by u^n = -1.
    # c[j] represents 2i sin((j+1)*pi/n). No floating point evaluations.
    def term(k):
        q, r = divmod(k, n)
        return {r: (-1 if q % 2 else 1)}

    def add(*parts):
        out = Counter()
        for sign, part in parts:
            for k, value in part.items():
                out[k] += sign*value
        return {k: v for k, v in out.items() if v}

    def mul(x, y):
        return add(*[(a*b, term(i+j)) for i, a in x.items() for j, b in y.items()])

    c = [add((1, term(j)), (-1, term(-j))) for j in range(1, n)]
    twice_cos = add((1, term(1)), (1, term(-1)))
    at = lambda j: c[j] if 0 <= j < n-1 else {}
    for j in range(n+1):
        coef = add((1, at(j)), (-1, mul(twice_cos, at(j-1))), (1, at(j-2)))
        assert coef == (c[0] if j in (0, n) else {})
    diagonal = add(*[(1, mul(x, x)) for x in c])
    adjacent = add(*[(2, mul(x, y)) for x, y in zip(c, c[1:])])
    assert adjacent == mul(twice_cos, diagonal)
    # Every required harmonic cancels on the rotated grid by equal
    # multiplicity of each root of a nontrivial cyclic subgroup.
    for g in range(1, n):
        counts = Counter((2*j+1)*g % (2*n) for j in range(n))
        assert len(counts) > 1 and len(set(counts.values())) == 1
        assert set(counts) == {(r+2*g) % (2*n) for r in counts}


def log_interval(x):
    # Bound 2 atanh((x-1)/(x+1)) by a partial sum and geometric tail.
    if x < 1:
        lo, hi = log_interval(1/Q(x))
        return -hi, -lo
    z = (Q(x)-1)/(x+1)
    terms = 256
    lo = 2*sum(z**j/j for j in range(1, 2*terms, 2))
    return lo, lo+2*z**(2*terms+1)/((2*terms+1)*(1-z*z))


def check_foreign_cut():
    from math import prod
    totals = {prod(p**i for p, i in zip((2, 3, 5), bits))
              for bits in product(range(2), repeat=3)}
    ratios = sorted({Q(a, b) for a, b in product(totals, repeat=2)})
    assert len(totals) == 8 and len(ratios) == 27
    # log(y/x) >= 2(y-x)/(y+x) for y >= x > 0.
    spacing = min(2*(y-x)/(y+x) for x, y in zip(ratios, ratios[1:]))
    assert spacing == Q(2, 19)
    a, b = log_interval(7)
    c, d = log_interval(11)
    low, high = 63732*a-51719*d, 63732*b-51719*c
    length = 8192
    assert 0 < low <= high < Q(1, 2*length)
    indices = {}
    for ratio in ratios:
        if ratio == 1:
            continue
        lo, hi = log_interval(ratio)
        k = round((lo+hi)/(low+high))
        left, right = sorted((k*low, k*high))
        assert max(hi-left, right-lo) <= Q(1, 4*length)
        indices[ratio] = k
    assert len(set(indices.values())) == 26
    assert all(indices[1/x] == -k for x, k in indices.items())
    m = len(indices)
    scale = length*spacing
    defect = Q(1, 8)+2*(m-1)/(scale-Q(1, 4))
    assert defect < 1
    bound = 2*m/(scale*(1-defect))
    assert bound < Q(1, 10)
    print("Cut {7,11}: signed gaps, deviation bound", m, bound)


def check_degree():
    # Each logarithm is rounded to a grid with error below one unit.
    # The scaled frequencies below include the half-window factor 4096.
    from math import factorial
    unit = 10**18

    def tone(p):
        lo, hi = log_interval(p)
        z = round(unit*lo)
        assert z-1 < unit*lo <= unit*hi < z+1
        return 4096*z

    a, b, c, d, e = map(tone, (2, 3, 5, 7, 11))
    gaps = [g for i, j, k in product(range(-1, 2), repeat=3)
            if (g := i*a+j*b+k*c) > 0]
    assert len(set(gaps)) == len(gaps) == 13 and min(gaps) > unit
    # Machin's formula and alternating series bound the error in pi.
    def atan_inv(q):
        return sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(20))

    pi = 3141592653589793238
    approx = 16*atan_inv(5)-4*atan_inv(239)
    assert abs(approx*unit-pi)+unit*Q(20, 41*5**41) < 1
    grid = 10**10
    error = Q(1, grid)

    def sinc(x):
        # For the rounded input, reduce modulo pi then bound the sine
        # by its degree-23 Taylor polynomial. Return a rounded rational.
        n = round(Q(x, pi))
        r = Q(x-n*pi, unit)
        assert abs(r) < 2 and abs(n) < 10**6 and abs(x) >= unit//10
        s = sum((-1)**j*r**(2*j+1)/factorial(2*j+1) for j in range(12))
        result = (-1)**(n % 2)*s*unit/x
        return Q(round(result*grid), grid)

    # Sinc is 1/2-Lipschitz by its cosine integral. Include input error,
    # sine range reduction and Taylor remainder, and final rounding.
    assert (Q(4096*407, 2*unit) + 10*(Q(10**6, unit)+Q(2**25, factorial(25)))
            + error/2 < error)

    def column(f):
        return [(sinc(f-g)+sinc(f+g))/2 for g in gaps]

    rhs = [-sinc(g) for g in gaps]
    modes = [[19,-14],
             [25,-20],
             [46,-38],
             [61,-49],
             [65,-52],
             [71,-58],
             [82,-67],
             [86,-70],
             [101,-81],
             [107,-87],
             [160,-129],
             [185,-149],
             [202,-164]]
    assert max(abs(k) for pair in modes for k in pair) == 202
    m = len(gaps)

    def solve(modes):
        cols = [column(i*d+j*e) for i, j in modes]
        # Gauss-Jordan on the rational midpoint matrix, with identity appended.
        rows = [list(row)+[Q(i == j) for j in range(m)] for i, row in enumerate(zip(*cols))]
        for i in range(m):
            pivot = next(j for j in range(i, m) if rows[j][i])
            rows[i], rows[pivot] = rows[pivot], rows[i]
            rows[i] = [x/rows[i][i] for x in rows[i]]
            for j in range(m):
                if j != i:
                    rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], rows[i])]
        inverse = [row[m:] for row in rows]
        norm = max(sum(map(abs, col)) for col in zip(*inverse))
        solution = [sum(x*y for x, y in zip(row, rhs)) for row in inverse]
        perturb = m*error*norm
        return solution, perturb

    solution, perturb = solve(modes)
    assert perturb < 1
    assert (sum(map(abs, solution))+perturb)/(1-perturb) < Q(1, 20)

    # Dual witness for every degree through 201. Skip oscillatory
    # evaluations when the reciprocal envelope already suffices.
    dual = [Q(x, 1000) for x in (-17774, -11794, 64234, -55233, -12020,
                                -35283, -9054, 2790, 32575, -48638, 67883,
                                -16415, -6195)]
    margin = sum(map(abs, dual))*error
    assert sum(x*y for x, y in zip(rhs, dual))-margin > Q(105, 1000)
    assert sum(map(abs, dual)) < 499
    checked = 0
    for i in range(202):
        for j in range(-201, 202):
            if i == 0 and j <= 0:
                continue
            f = abs(i*d+j*e)
            if f > max(gaps)+500*unit:
                continue
            envelope = sum(abs(y)*(Q(unit, abs(f-g))+Q(unit, f+g))/2
                           for g, y in zip(gaps, dual))
            if envelope+margin <= 1:
                continue
            checked += 1
            assert abs(sum(x*y for x, y in zip(column(f), dual)))+margin < Q(101, 100)
    print("Minimum box degree 202, explicit dual columns", checked)

    # A different basis for the pointwise tolerance.
    small = [(19, -14), (25, -20), (38, -30), (46, -38), (61, -49),
             (63, -50), (65, -52), (71, -58), (80, -65), (82, -67),
             (86, -70), (101, -81), (107, -87)]
    assert max(abs(k) for pair in small for k in pair) == 107
    amplitudes, perturb = solve(small)
    size = sum(map(abs, amplitudes))
    assert perturb < 1 and size > Q(11, 100)
    scale = 10**9
    coeff = [round(scale*x) for x in amplitudes]
    drift = perturb*(1+size)/(1-perturb)+Q(m, 2*scale)
    assert drift < Q(1, 100000)
    # New torus coordinates given by rows (5,-4), (16,-13).
    modes2 = [(13*i+16*j, -4*i-5*j) for i, j in small]
    assert [(5*u+16*v, -4*u-13*v) for u, v in modes2] == small
    n = 512
    cosines = []
    for k in range(n):
        x = Q(2*(k if k <= n//2 else k-n)*pi, n*unit)
        assert abs(x) < 4
        z = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(15))
        cosines.append(round(scale*z))
    assert Q(4**30, factorial(30))+Q(1, unit) < Q(1, 2*scale)
    peak = max(abs(sum(c*cosines[(u*i+v*j) % n]
                       for c, (u, v) in zip(coeff, modes2)))
               for i in range(n) for j in range(n))
    sample_bound = Q(peak+sum(map(abs, coeff)), scale**2)
    curvature = sum(Q(abs(c), scale)*(abs(u)+abs(v))**2
                    for c, (u, v) in zip(coeff, modes2))
    between = curvature*Q(22, 7*n)**2/2
    assert sample_bound < Q(996, 10000) and between < Q(17, 100000)
    assert sample_bound+between+drift < Q(1, 10)

    # Dual lower bound using Parseval instead of the coefficient sum.
    witness = [Q(x, 10000) for x in (-51448, -161964, 806, 1522, -20705,
                                     -32013, -15366, 17265, 4368, -9624,
                                     83407, -9867, 42)]
    radius = error*sum(map(abs, witness))
    lower = sum(y*x for y, x in zip(witness, rhs))-radius
    squared = Q(0)
    for i in range(40):
        for j in range(-39, 40):
            if not i and j <= 0:
                continue
            f = abs(i*d+j*e)
            bound = abs(sum(y*x for y, x in zip(witness, column(f))))
            squared += (bound+radius)**2
    assert lower > 0 and lower**2 > Q(2, 100)*squared
    print("Pointwise 10%: degrees 0 through 39 excluded, degree 107 certified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cases = {tuple(sorted(map(sum, product((0, a), (0, b), (0, c)))))
             for a, b, c in product(range(1, 8), repeat=3)}
    distinct = [tones for tones in cases if len(set(tones)) == 8]
    assert distinct
    print("Binary spectra and cancelled gaps", len(distinct),
          sum(check_convolution(tones) for tones in distinct))
    for size in [*range(2, 65), 125, 216]:
        check_arc(size)
    print("65 exact arc certificates, including n^3 for n = 2 through 6")
    check_foreign_cut()
    check_degree()
