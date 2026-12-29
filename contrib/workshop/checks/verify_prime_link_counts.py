# SPDX-License-Identifier: Apache-2.0
"""Exact identities and floating regressions for docs/PRIME_LINK_COUNTS.md."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import cos, exp, expm1, factorial, fsum, log, log1p, pi, prod, sin, sqrt

if not __debug__:
    raise SystemExit("Assertions are required. Rerun without -O.")


def coefficients():
    """Compute -log J0 via division of ordinary series in z²."""
    j = [Q((-1)**i, 4**i * factorial(i)**2) for i in range(11)]
    a = [Q(0)]
    for n in range(1, len(j)):
        # J0 times (-log J0)' = -J0'
        a.append(-j[n] - sum((i*a[i]*j[n-i] for i in range(1, n)), Q(0))/n)
        rhs = sum(i*(n-i)*a[i]*a[n-i] for i in range(1, n))
        assert a[n] > 0 and n*n*a[n] == (rhs if n > 1 else Q(1, 4))
    # Gaussian even moments at orders 2, 4 and 6 after division by t².
    p, q, r = a[2], 3*a[3], -15*a[2]**2/2
    assert (p, q, r) == (Q(1, 64), Q(1, 192), -Q(15, 8192))
    assert (2*p, 2*q, 2*r+p*p) == (Q(1, 32), Q(1, 96), -Q(7, 2048))


def frame(weights):
    """One representative per line, squared norm and multiplicity."""
    for v in product((-1, 0, 1), repeat=3):
        length2 = sum(x*x for x in v)
        if length2 and v > (0, 0, 0) and weights[length2-1]:
            yield v, length2, weights[length2-1]


def triples(n):
    for i in range(n+1):
        for j in range(n-i+1):
            yield i, j, n-i-j


def multinomial(indices):
    return factorial(sum(indices)) // prod(factorial(i) for i in indices)


def powers(lines, j):
    """All monomial coefficients in sum of the 2j-th powers."""
    for powers_ in triples(2*j):
        terms = (Q(w * prod(x**s for x, s in zip(v, powers_)), length2**j)
                 for v, length2, w in lines)
        yield powers_, multinomial(powers_) * sum(terms)


def radial(j):
    return {tuple(2*i for i in e): multinomial(e) for e in triples(j)}


AXES, CUBE, LEBEDEV = (1, 0, 0), (8, 0, 9), (40, 32, 27)


def frame_tests():
    count = 0
    for weights, q, k in [(AXES, 3, 2), (CUBE, 60, 3), (LEBEDEV, 420, 4)]:
        lines = list(frame(weights))
        assert sum(w for _, _, w in lines) == q
        for j in range(1, k+1):
            sphere = radial(j)
            diff = {e: f - Q(q, 2*j+1)*sphere.get(e, 0) for e, f in powers(lines, j)}
            count += len(diff)
            assert any(diff.values()) == (j == k)
        # Apply the Laplacian to the first nonzero difference.
        for e in triples(2*k-2):
            assert sum((h+2)*(h+1)*diff[e[:i]+(h+2,)+e[i+1:]]
                       for i, h in enumerate(e)) == 0
        if weights == LEBEDEV:
            assert dict(powers(lines, 4))[8, 0, 0] == Q(148, 3)
    # Check the cubic expression for F3 on the simplex by polynomial
    # interpolation. Each independent variable has degree at most 3.
    f = dict(powers(list(frame(CUBE)), 3))
    assert all(c == 0 for e, c in f.items() if any(h % 2 for h in e))

    def cube_value(x, y, z):
        val = sum(c*x**(a//2)*y**(b//2)*z**(d//2) for (a, b, d), c in f.items())
        assert val == Q(28, 3) - 8*(x*y+x*z+y*z) + 88*x*y*z
        return val

    for i, j in product(range(4), repeat=2):
        cube_value(Q(i, 6), Q(j, 6), Q(6-i-j, 6))
    values = [cube_value(*(Q(x, sum(v)) for x in v)) for v in
              [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 1, 9)]]
    assert (min(values), max(values)) == (Q(22, 3), Q(268, 27))
    assert (max(values)-min(values))/(2*96*1000) == Q(7, 518400)
    assert (1-Q(1, 3))*4/(2*32) == Q(1, 24)
    return count


def prime_tests():
    """Convolve Fourier coefficients exactly, keyed by rational frequency ratio."""
    modes = {2: Q(3, 5), 3: Q(4, 5), 5: Q(1)}
    atoms = {r: w/2 for p, w in modes.items() for r in (Q(p), Q(1, p))}
    b = sum(modes.values())
    row = {Q(1): Q(1)}
    count = 0
    for degree in range(1, 11):
        new = defaultdict(Q)
        for r, c in row.items():
            for s, w in atoms.items():
                new[r*s] += c*w
        row = new
        assert sum(row.values()) == b**degree
        assert all(max(r.numerator, r.denominator) <= 5**degree for r in row)
        count += len(row)
        if degree % 2:
            assert 1 not in row
        elif degree == 2:
            assert row[1] == 1
        elif degree == 4:
            assert row[1] == 3 - Q(3, 8)*sum(w**4 for w in modes.values())
            # Integrate each Fourier character and compare to direct midpoint
            # integration of the actual prime motion for a small window.
            end = 7
            exact = fsum(float(c) * (sin(end*log(r))/(end*log(r)) if r != 1 else 1)
                         for r, c in row.items())
            n = 20_000
            direct = fsum(sum(float(w)*cos(log(p)*end*(i+0.5)/n)
                              for p, w in modes.items())**4 for i in range(n))/n
            assert abs(exact-direct) < 1e-7
    return count


def window_tests():
    """Test Chebyshev bounds for |cos(t log 2) + cos(t log 3)|."""
    # This projection has variance 1. The Haar count is 8/π² by the
    # sum-to-product identity applied to two independent uniform angles.
    ratios = (Q(2), Q(3), Q(1, 2), Q(1, 3))
    previous = {Q(1): Q(1)}
    current = {r: Q(1, 4) for r in ratios}
    total = Q(0)
    series = defaultdict(Q, {Q(1): Q(2)})  # approximate π |X/2|
    for degree in range(2, 11):
        new = defaultdict(Q)
        for r, c in current.items():
            for s in ratios:
                new[r*s] += c/2
        for r, c in previous.items():
            new[r] -= c
        previous, current = current, new
        assert sum(current.values()) == 1
        assert sum(map(abs, current.values())) <= 3**degree
        if degree % 2:
            continue
        k = degree//2
        factor = Q(4*(-1)**(k+1), 4*k*k-1)
        total += abs(factor)
        tail = Q(2, 2*k+1)
        assert total + tail == 2
        for r, c in current.items():
            series[r] += c*factor
        assert abs(2*float(series[1])/pi - 8/pi**2) <= 2*float(tail)/pi
        end = 100*9**degree
        delta = fsum(float(c)*sin(end*log(r))/(end*log(r))
                     for r, c in series.items() if r != 1)
        assert abs(delta) <= 4*9**degree/end
        # Add the time truncation uncertainty to the computed discrepancy.
        discrepancy = abs(2*(float(series[1])+delta)/pi - 8/pi**2)
        assert discrepancy + 2*float(tail)/pi <= 8/pi*(1/(2*k+1) + 9**degree/end)


def log_bessel(z2):
    # Arguments stay small on the truncated numerical integration window.
    assert 0 <= z2 <= 3
    term = 1.0
    terms = []
    for i in range(1, 16):
        term *= -z2/(4*i*i)
        terms.append(term)
    return log1p(fsum(terms))


def squared_count(weights, m, x):
    """Floating regression only. Compare against the Gaussian under the integral."""
    groups = defaultdict(int)
    for v, length2, w in frame(weights):
        groups[Q(sum(a*b for a, b in zip(x, v))**2, length2*sum(a*a for a in x))] += w
    q = sum(groups.values())
    terms = [(6*float(dot2)/(q*m), m*w) for dot2, w in groups.items() if dot2]

    def integrand(t):
        log_phi = fsum(n*log_bessel(r2*t*t) for r2, n in terms)
        return -exp(-t*t/2)*expm1(log_phi+t*t/2)/(t*t)

    step = 1/128
    correction = step*fsum(integrand((i+0.5)*step) for i in range(12*128))
    return (1+sqrt(2/pi)*correction)**2


def regressions():
    # Two fixed directions only. The proof supplies the minimax limit.
    for weights, base, power, low, limit in [
            (AXES, 128, 1, (1, 1, 1), 1/24),
            (CUBE, 8, 2, (1, 1, 0), 7/518400)]:
        high = (1, 0, 0) if weights == AXES else (1, 1, 1)
        estimated = []
        for m in (base, 2*base, 4*base):
            spread = squared_count(weights, m, high) - squared_count(weights, m, low)
            estimated.append(spread*m**power/2)
        errors = [abs(x/limit-1) for x in estimated]
        assert errors[0] > errors[1] > errors[2] and errors[2] < 0.01
        print(f"Two-ray scaled error, q={sum(w for _, _, w in frame(weights))}:",
              *(f"{x:.9g}" for x in estimated), f"(limit {limit:.9g})")


if __name__ == "__main__":
    coefficients()
    print("Exact series through degree 20 and frame coefficients:", frame_tests())
    print("Fourier terms through power 10:", prime_tests())
    window_tests()
    print("Chebyshev window checks through degree 10 passed")
    regressions()
