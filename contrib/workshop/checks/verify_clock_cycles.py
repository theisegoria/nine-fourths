# SPDX-License-Identifier: Apache-2.0
"""Exact checks for CLOCK_CYCLES.md. No third-party dependencies."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, prod

if not __debug__:
    raise SystemExit("Assertions are required. Rerun without -O.")


def moments(edges, order):
    """Constant terms by directed edge balance. Weights here are integers."""
    n = 1+max(v for e in edges for v in e)
    zero = (0,)*n
    terms = {zero: 1}
    values = [Q(1)]
    for degree in range(1, order+1):
        new = defaultdict(int)
        for exponents, value in terms.items():
            for (i, j), weight in edges.items():
                for a, b in ((i, j), (j, i)):
                    powers = list(exponents)
                    powers[a] -= 1
                    powers[b] += 1
                    new[tuple(powers)] += value*weight
        terms = new
        values.append(Q(terms.get(zero, 0), 2**degree))
    return values


def independent(weights, order):
    """A different computation using independence of the edge angles."""
    answer = [Q(1)]+[Q(0)]*order
    for weight in weights:
        new = []
        for j in range(order+1):
            new.append(sum(answer[j-k]*comb(j, k)*comb(k, k//2)*Q(weight, 2)**k
                           for k in range(0, j+1, 2)))
        answer = new
    return answer


def coefficients(m):
    b = [Q(1)]
    for i in range(1, len(m)):
        b.append(b[-1]*Q(3-2*i, 2*i))
    return [sum(b[i]*b[n-i]*m[i]*m[n-i] for i in range(n+1)) for n in range(len(m))]


def signed_graphs():
    count = 0
    for gains in product((-1, 0, 1), repeat=6):
        if not any(gains):
            continue
        edges = {e: v for e, v in zip(combinations(range(4), 2), gains) if v}
        a, b, c, d, e, f = gains  # 01, 02, 03, 12, 13, 23
        triangle = a*b*d+a*c*e+b*c*f+d*e*f
        square = a*c*d*f+a*b*e*f+b*c*d*e
        n2, n4 = (sum(x**j for x in gains) for j in (2, 4))
        m = moments(edges, 4)
        p = coefficients(m)
        assert m[:3] == [1, 0, Q(n2, 2)]
        assert m[4] == Q(3*n2*n2, 4)-Q(3*n4, 8)+3*square
        assert p[2] == -Q(n2, 8)
        assert p[3] == Q(3*triangle, 16)
        assert p[4] == (-5*m[4]+m[2]**2)/64
        count += 1
    return count


def cycles():
    for g in range(3, 7):
        ring = {(i, (i+1) % g): (-1 if i == 0 else i+1) for i in range(g)}
        observed = moments(ring, g)
        baseline = independent(ring.values(), g)
        assert observed[:-1] == baseline[:-1]
        assert observed[g]-baseline[g] == Q(factorial(g)*prod(ring.values()), 2**(g-1))


def forms(x):
    a, b, c = x
    return a*a-b*b-c*c, 2*a*b, 2*a*c


def radial(x):
    return sum(a*a for a in x)


def from_quadratic(values, n, x):
    """Fit degree 2n coefficients on the axes and their pairwise sums."""
    unit = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    diag = [values[e][n] for e in unit]
    answer = sum(h*a*a for h, a in zip(diag, x))
    for i, j in combinations(range(3), 2):
        pair = tuple(a+b for a, b in zip(unit[i], unit[j]))
        cross = values[pair][n]/2**(n-1)-diag[i]-diag[j]
        answer += cross*x[i]*x[j]
    return answer*radial(x)**(n-1)


def metric_tests():
    for triangle in (True, False):
        shape = [(0, 1), (1, 2), (0, 2) if triangle else (2, 3)]
        values = {}
        # Homogeneous polynomials of degree ≤8 are determined by this
        # triangular grid in the chart x₃=1. Also test x₃=0 explicitly.
        points = [(i, j, 1) for i in range(9) for j in range(9-i)]
        for x in points + [(1, 0, 0), (0, 1, 0), (1, 1, 0)]:
            q = forms(x)
            assert radial(q) == radial(x)**2
            m = moments(dict(zip(shape, q)), 4)
            p = coefficients(m)
            assert p[2] == -Q(radial(x)**2, 8)
            if triangle:
                assert p[3] == Q(3*prod(q), 16)
            else:
                assert m == independent(q, 4)
                assert p[4] == Q(15*sum(y**4 for y in q)-28*radial(x)**4, 512)
            values[x] = p
        first = next(n for n in range(2, 5)
                     if any(p[n] != from_quadratic(values, n, x) for x, p in values.items()))
        assert first == (3 if triangle else 4)
    assert Q(3, 16)**2/Q(27) == Q(1, 16**2*3)
    assert Q(15, 512)*(1-Q(1, 3))/2 == Q(5, 512)


def extrema_checks():
    # Compute G from binomial coefficients rather than its ratio recurrence.
    b = Q(1)
    g = []
    for n in range(1, 103):
        b *= Q(3-2*n, 2*n)
        if n % 2 == 0:
            g.append(-b*(n//2)*Q(comb(n, n//2), 2**n))
    for k, (a, b) in enumerate(zip(g, g[1:])):
        assert b/a == (k+Q(3, 4))*(k+Q(5, 4))/((k+1)*(k+2)) < 1
        assert (k+1)*b-k*a <= a
    assert Q(5, 2)**2/3 < Q(3, 2)**2  # strict contrast inequality
    # Compare endpoint moments and the first nonzero coefficient.
    triangle = moments({(0, 1): 1, (1, 2): 1, (0, 2): 1}, 11)
    assert triangle[3] == Q(3, 2)
    assert all(m > 0 for m in triangle[2:])
    # Divide the kth moment by sqrt(3)^k for q=(1,1,1)/sqrt(3).
    assert coefficients(triangle)[3]**2/27 == Q(1, 16**2*3)
    axis = independent([1], 20)
    equal = independent([1, 1, 1], 20)
    equal = [m/3**(i//2) for i, m in enumerate(equal)]
    assert axis[:4] == equal[:4]
    assert all(axis[j] < equal[j] for j in range(4, 21, 2))
    assert (coefficients(axis)[4]-coefficients(equal)[4])/2 == Q(5, 512)


def derivative_checks():
    # Check the strict derivative sign on a rational sampling of ordered
    # magnitudes. Multiply through by the positive c R to avoid division.
    count = 0
    for a, b, c in product(range(1, 11), range(11), range(1, 11)):
        if not a >= c >= b or a*a+b*b+c*c > 100:
            continue
        a, b, c = Q(a, 10), Q(b, 10), Q(c, 10)
        for t in (Q(1, 4), Q(1, 3), Q(577, 1000)):
            for cosine in (Q(i, 4) for i in range(-4, 5)):
                p = 2*a*b
                r = 1+t*c*cosine
                z = t*t*(a*a+b*b+p*cosine)/r**2
                assert 0 <= z < 1
                assert t*p < c*r*(3+z)/2
                assert t*t*p/r**2-2*t*c*z/r < 3*t*c*(1-z)/(2*r)
                count += 1
    return count


def gram_endpoints():
    """Pairs (a,b) stand for a + b sqrt(3). Check matrices before global scaling."""
    def add(*matrices):
        return [[(sum(a), sum(b)) for a, b in
                 (zip(*entries) for entries in zip(*rows))] for rows in zip(*matrices)]

    def scale(a, b, matrix):
        return [[(a*x+3*b*y, b*x+a*y) for x, y in row] for row in matrix]

    def transpose(matrix):
        return [list(row) for row in zip(*matrix)]

    def multiply(left, right):
        def dot(row, column):
            return (sum(a*x+3*b*y for (a, b), (x, y) in zip(row, column)),
                    sum(b*x+a*y for (a, b), (x, y) in zip(row, column)))
        return [[dot(row, col) for col in zip(*right)] for row in left]

    def permutation(*indices):
        return [[(1 if i == j else -1 if i == -j else 0, 0) for j in range(1, 5)]
                for i in indices]

    ident = permutation(1, 2, 3, 4)
    p = permutation(1, -2, -3, 4)
    q = permutation(2, 1, 4, 3)
    r = permutation(3, -4, 1, -2)
    j = multiply(multiply(p, q), r)
    targets = [[row[:3] for row in mat[:3]] for mat in [p, q, r]]
    eye3 = [row[:3] for row in ident[:3]]
    zero = scale(0, 0, eye3)

    def check(stack, denominator, edges, sign):
        # Each block is scaled by a common sqrt(denominator).
        a = [[row[:3] for row in block] for block in stack]
        gram = [multiply(transpose(x), x) for x in a]
        assert add(*gram) == scale(denominator, 0, eye3)
        for i, k in combinations(range(len(a)), 2):
            xy = multiply(transpose(a[i]), a[k])
            expected = zero
            if (i, k) in edges:
                target = targets[edges.index((i, k))]
                expected = scale(0, sign*denominator//3, target)
            assert add(xy, transpose(xy)) == expected

    for sign in (-1, 1):
        star = [scale(0, 1, ident)] + [scale(sign, 0, a) for a in (p, q, r)]
        check(star, 6, [(0, 1), (0, 2), (0, 3)], sign)
        u = scale(Q(1, 2), 0, add(scale(0, sign, ident), scale(-1, 0, j)))
        assert multiply(transpose(u), u) == ident
        assert multiply(multiply(u, u), u) == scale(-1, 0, j)
        pu, qu, ru = [multiply(a, u) for a in (p, q, r)]
        assert multiply(multiply(pu, qu), ru) == ident
        triangle = [ident, pu, multiply(pu, qu)]
        check(triangle, 3, [(0, 1), (1, 2), (0, 2)], sign)
        # All cosines one. I + sign*(R1+R2+R3)/sqrt(3) has
        # eigenvalue zero at the endpoint, and negative beyond it.
        total = add(*targets)
        vector = [[(1, -sign)], [(1, 0)], [(1, 0)]]
        assert multiply(total, vector) == scale(0, -sign, vector)


def tree_tests():
    """Check first nonradial frame moments, including the 420-line example."""
    for multiplicities, count, first in [((8, 0, 9), 60, 3), ((40, 32, 27), 420, 4)]:
        directions = []
        for v in product((-1, 0, 1), repeat=3):
            if v > (0, 0, 0):
                d = radial(v)
                directions.append((v, d, multiplicities[d-1]))
        assert sum(w for _, _, w in directions) == count
        for j in range(1, first+1):
            # Independent moments in the y-chart, with no square roots.
            errors = []
            for p in range(2*j+1):
                for q in range(2*j+1-p):
                    f = sum(w*Q((p*a+q*b+c)**(2*j), d**j)
                            for (a, b, c), d, w in directions)
                    errors.append(f-Q(count*(p*p+q*q+1)**j, 2*j+1))
            assert any(errors) == (j == first)


if __name__ == "__main__":
    print("Signed graphs through fourth order:", signed_graphs())
    cycles()
    metric_tests()
    tree_tests()
    extrema_checks()
    gram_endpoints()
    print("Triangle and star Gram endpoints, both signs, passed over Q(sqrt(3))")
    print("G ratios, triangle/tree endpoint moments, derivative sign tests:", derivative_checks())
    print("Girth 3–6, metric obstructions at 3 and 4, and design orders 6 and 8 passed")
