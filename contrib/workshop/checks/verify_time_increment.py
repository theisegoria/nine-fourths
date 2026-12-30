# SPDX-License-Identifier: MIT
"""Exact finite Galerkin and uncut Euler shock-free shear certificates.

Requires only Python 3 in normal mode with assertions active.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import factorial

if not __debug__:
    raise SystemExit("Use normal Python mode with assertions active.")

RHO, Q, EPS = F(3, 2), F(9, 8), F(1, 256)
TAU, LAM = F(1, 10), F(1, 1310720)
A_UP, A_LOW, P_UP = 2900, 2421, 45
BETA = (0, 1, -1, 2)
STEPS = (-2, -1, 1, 2)
DET = defaultdict(list)
for p in permutations(range(4)):
    if p[0] == 0 or p[1] == 1:
        continue
    sign = (-1) ** sum(i > j for r, i in enumerate(p) for j in p[r + 1 :])
    a, d, y, z = -BETA[p[0]], 1 - BETA[p[1]], 1 - BETA[p[2]], BETA[p[3]]
    assert a + d + y == z
    DET[y, z].append((sign, a, d))
assert sum(map(len, DET.values())) == 14
assert {z: -sum(v for y in BETA for v, _, _ in DET[y, z]) for z in BETA} == {
    -1: 1, 0: 0, 1: 0, 2: -1
}


@lru_cache(None)
def response(freqs, y, z):
    """E under the signed derivative measure of x_freqs y_y conjugate(y_z)."""
    answer = 0
    for sign, a, d in DET[y, z]:
        c = Counter(freqs)
        weight = sign * c[a]
        c[a] -= 1
        weight *= c[d]
        c[d] -= 1
        if weight and c[1] == c[-1] and c[2] == c[-2]:
            answer += weight * factorial(c[1]) * factorial(c[2]) / RHO ** (c[1] + c[2])
    return answer


def coefficients(lower, upper, r, lag=False, degree=13):
    """Lie derivatives of |Y_r|² or Y_r(t) conjugate(Y_r(0)), after scalar heat.

    State (y,z,x,m) denotes Y_y conjugate(Y_z) times a monomial in signed
    x frequencies. At order k the factored multiplier is
    (-i)^j λ^(k-j) A^(k-j-m) P^m, where j=len(x).
    """
    states = {(r, r, (), 0): 1}
    coeff = Counter()
    for k in range(1, degree + 1):
        nxt = defaultdict(int)
        for (y, z, x, m), count in states.items():
            if not count:
                continue
            d1, d2 = y + 1, 0 if lag else z + 1
            nxt[y, z, x, m] -= count * (d1**2 + d2**2 + sum(t*t for t in x))
            nxt[y, z, x, m + 1] -= 2 * count * (d1 + d2)
            for s in STEPS:
                new_x = tuple(sorted(x + (s,)))
                if lower <= y - s <= upper:
                    nxt[y - s, z, new_x, m] += count
                if not lag and lower <= z + s <= upper:
                    nxt[y, z + s, new_x, m] -= count
        states = nxt
        subtotal = Counter()
        for (y, z, x, m), count in states.items():
            j = len(x)
            if count and j % 2 == 0 and y in BETA and z in BETA:
                assert 0 <= m <= k - j
                subtotal[j, m] += count * response(x, y, z) * (-1) ** (j // 2)
        for (j, m), value in subtotal.items():
            if value:
                assert j >= 2
                coeff[k, j, m] = 2 * EPS * (Q ** (j - 1) - 1) * value / factorial(k)
    return coeff


def path_bound(j):
    """Majorize all j-advection terms by labelled Gaussian pairings."""
    assert j >= 2 and j % 2 == 0
    h = (j - 2) // 2
    choices = 14 * 4 * j * (j - 1) * factorial(2*h) * 16**h
    paired = F(choices, factorial(j) * 2**h * factorial(h)) / RHO**h
    assert paired == 56 * (8 / RHO)**h / factorial(h)
    return 2 * EPS * (Q ** (j - 1) - 1) * paired * TAU**j


def tail():
    """Bound the Taylor tail of order >=14 at all 0<=τ<=TAU, 0<=λ<=LAM."""
    assert 36 * A_UP + 12 * P_UP <= 105000
    first = sum(
        path_bound(j) * (LAM * (210000 + 11600*j) * TAU)**(14-j) / factorial(14-j)
        for j in range(2, 14, 2)
    )
    ratio = (8 / RHO) * TAU**2 * (Q**15 - 1) / (Q**13 - 1) / 7
    assert ratio < F(1, 2)
    total = first + 2 * path_bound(14)
    assert total < F(11, 10**13)
    return total


def jets(coeff, upto):
    return {key: value for key, value in coeff.items() if key[0] <= upto and value}


def max_term(key, value):
    k, j, m = key
    return abs(value) * TAU**k * LAM**(k-j) * A_UP**(k-j-m) * P_UP**m



def single_lag(lower, upper, known):
    # Degree 13 expansions for energy (all terminal passive modes)
    # and the only four potentially different lag coefficients.
    full = Counter()
    for r in range(lower, upper+1):
        full.update(known[r] if r in known else coefficients(lower, upper, r))
    assert not jets(full, 5)
    energy_error = sum(max_term(k, v) for k, v in full.items())
    energy_error += (upper-lower+1)*tail()
    assert energy_error <= TAU**2 / 10**8
    total = F()
    for r, sign in zip((-1, 0, 1, 2), (1, 0, 0, -1)):
        lag = coefficients(lower, upper, r, lag=True)
        assert jets(lag, 2) == ({(2, 2, 0): F(sign, 1024)} if sign else {})
        total += sum(max_term(k,v) for k,v in lag.items() if k[0]>2) + tail()
    assert total <= TAU**2 / 10000
    lower_bound = F(99, 100)*(F(3,4096)-F(1,10000))
    assert 4*lower_bound-F(2,10**8) > F(1,500)
    assert 4*F(3,4)*2*EPS*(Q-1-2*Q**3*TAU**2/RHO) > F(1,500)
    assert 3*42+1 == 127 and 3*45+1 == 136
    assert F(127, 128)>F(2, 3) and F(136,128)<F(4,3)
    assert F(3*24,128)>F(1,2) and F(3*27,128)<1
    assert F(11,12)-F(1,6)==F(3,4)
    print("Two events suffice, energy and lag remainders certified", lower, upper)


def check_interval(lower, upper):
    en0 = coefficients(lower, upper, 0)
    en2 = coefficients(lower, upper, -2)
    shell = en0.copy()
    shell.update(en2)
    axis = coefficients(lower, upper, -1)
    lag = coefficients(lower, upper, -1, lag=True)
    single_lag(lower, upper, {-1: axis, 0: en0, -2: en2})
    # All responses are differences between μ_+ and μ_-, conditional on
    # the terminal branch. No probability 1/4 or n^(-2/3) prefactors here.
    assert jets(lag, 2) == {(2, 2, 0): F(1, 1024)}
    assert jets(shell, 4) == {
        (4, 2, 0): F(30, 1024), (4, 2, 1): F(36, 1024), (4, 2, 2): F(11, 1024)
    }
    assert jets(axis, 4) == {
        (4, 2, 0): -F(49, 3072), (4, 2, 1): -F(18, 1024), (4, 2, 2): -F(5, 1024)
    }
    hh = F(26281, 566231040)
    assert shell[6, 6, 0] == hh
    assert axis[6, 6, 0] == (-hh if upper == 4 else 0)
    if upper == 5:
        assert axis[8, 8, 0] == F(2685817, 76101451776)
    # Independent limit check for the uncut two-time expression through τ⁴.
    for k in (2, 4):
        h = (k - 2) // 2
        assert lag[k, k, 0] == 2 * EPS * (Q ** (k-1) - 1) * (-2/RHO)**h / factorial(h)
    # Compare the fifth-order heat term to just the A² term in order four.
    # For all higher negative terms, factor out (τ/TAU)^6.
    for coeff in (shell,):
        fifth = sum(max_term(k, v) for k, v in coeff.items() if k[0] == 5 and v < 0)
        assert all(j == 2 for (k, j, m), v in coeff.items() if k == 5 and v)
        assert fifth < F(30, 1024) * TAU**4 * LAM**2 * A_LOW**2
        high = sum(max_term(k, v) for k, v in coeff.items() if k[0] >= 6 and v < 0)
        high += 2 * tail()
        guaranteed = hh - high / TAU**6
        assert guaranteed > F(39, 10**6)
    lag_err = sum(max_term(k, v) for k, v in lag.items() if k[0] > 2) + tail()
    lag_lb = F(1, 1024) - lag_err / TAU**2
    assert lag_lb > F(9, 10**4)
    # The inviscid axial leading term is negative for upper=4 and positive
    # for upper=5. For n>=2, at least half the blocks have upper=4.
    deg = 6 if upper == 4 else 8
    axis_tail = sum(max_term(key, v) for key, v in axis.items() if key[0] == key[1] > deg)
    axis_tail += tail()
    if upper == 4:
        assert hh - axis_tail / TAU**6 > F(4, 10**5)
    else:
        assert axis_tail + axis[8, 8, 0] * TAU**8 < F(2, 10**6) * TAU**6

    # For all allowed viscosities, negative fourth-order terms dominate
    # the fifth, leaving the same average sign at a controlled price.
    fifth = sum(max_term(k, v) for k, v in axis.items() if k[0] == 5 and v > 0)
    assert all(j == 2 for (k, j, m), v in axis.items() if k == 5 and v)
    assert fifth < F(49, 3072) * TAU**4 * LAM**2 * A_LOW**2
    high = sum(max_term(k, v) for k, v in axis.items() if k[0] >= 6 and v > 0)
    assert high + tail() < F(6, 10**6) * TAU**6
    assert (-hh/2 + F(6, 10**6)) * F(99, 100) < -F(16, 10**6)
    assert guaranteed * F(99, 100) > F(37, 10**6)
    assert lag_lb * F(99, 100) > F(8, 10**4)
    assert 1 - 2*LAM*TAU > F(99, 100)
    assert (Q-1)/Q > 2*(Q**2-1)*TAU**2/RHO
    print(f"[{lower},{upper}] lower estimates for shell/τ⁶ and lag/τ²:",
          float(guaranteed), float(lag_lb))


def index_bounds():
    assert 41**2 + 24**2 + 9**2 > 48**2
    assert 46**2 + 27**2 + 12**2 < 55**2
    assert 42**2 + 24**2 + 9**2 == A_LOW
    assert 45**2 + 27**2 + 12**2 < A_UP
    assert (2 * 1024)**3 * 128**4 >= 1310720**3
    for n in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512):
        cut = 256*n - 1
        wells = Counter()
        for i in range(n):
            a = 42*n + 3*i
            upper = (cut - n)//a - 1
            lower = -((cut + n)//a) - 1
            direct = [r for r in range(-20, 21) if abs((r+1)*a + n) <= cut]
            assert direct == list(range(lower, upper + 1))
            assert (lower, upper) in {(-7, 5), (-7, 4), (-6, 4)}
            wells[upper] += 1
        assert wells[5] == (n+5)//6
        assert n == 1 or wells[4] * 2 >= n


def three_site_symbol():
    """Verify every coefficient with unrestricted complex Y probes at 3 sites.

    Factor out the passive ±υ dependence into complex probe labels.
    The two X slots are arbitrary signed differences from site zero.
    The nonzero exponents k_1,k_2 are the two relative ξ positions.
    """
    symbol = Counter()
    for (y, z), terms in DET.items():
        for sig, a, d in terms:
            for i in (1, 2):
                for j in (1, 2):
                    for m in range(3):
                        for n in range(3):
                            for il in (0, i):
                                for jl in (0, j):
                                    sign = sig * (-1 if il else 1) * (-1 if jl else 1)
                                    k = Counter()
                                    for site, mode in ((il, a), (jl, d), (m, y), (n, -z)):
                                        k[site] += mode
                                    symbol[min(i, j), max(i, j), m, n, k[1], k[2]] += sign
    assert not any(symbol.values())
    print("Three unrestricted complex passive values with two active differences: pass")



def spatial_design():
    count = 0
    for K in range(1, 17):
        b = 2*K+1
        codes = set()
        for k in product(range(-K, K+1), repeat=3):
            if k == (0, 0, 0):
                continue
            code = k[0]+b*k[1]+b*b*k[2]
            assert 0 < abs(code) <= (b**3-1)//2
            assert code not in codes
            codes.add(code)
            assert any(x % 2**(j+1) == 2**j for x in k for j in range(K.bit_length()))
            count += 1
        assert len(codes) == b**3-1
        assert 2**(3*K.bit_length()) >= (K+1)**3
        if not (K & (K+1)):
            assert 2**(3*K.bit_length()) == (K+1)**3
    print("One-offset codes and dyadic gain-four coverage", count)
    tested = 0
    for K in range(1, 17):
        b = K+1
        N = b**3
        ids = {i+b*j+b*b*k for i, j, k in product(range(b), repeat=3)}
        assert ids == set(range(N))
        codes = {i+b*j+b*b*k for i, j, k in product(range(-K, K+1), repeat=3)
                 if (i, j, k) != (0, 0, 0)}
        assert codes == set(range(1-N, N)) - {0}
        assert min(min(a % N, -a % N) for a in codes) == 1
        for Q in (2, 3, 4, 5, 6, 7, 8, 9, 10, N, N+1):
            powers = [Q]
            while powers[-1] < N:
                powers.append(powers[-1]*Q)
            assert Q**(len(powers)-1) < N <= Q**len(powers)
            for a in codes:
                p = next(p for p in powers if a % p)
                # Exact fraction of a turn, with circular distance at least 1/Q.
                assert Q*min(a % p, -a % p) >= p
                tested += 1
    print("Optimal offset counts across wave and threshold cases", tested)


def two_event_rule():
    # Gaussian integers. For central reflection the Fourier vectors
    # at each of two times are conjugated together with probability 1/2.
    # This leaves real nonsymmetric cross matrices. Test the complete
    # time-difference covariance including off-diagonal entries.
    vectors = [(3+2j, 1-2j), (1-4j, 3j), (1, 1j), (1j, 0), (0, 0)]
    for x, y in product(vectors, repeat=2):
        for a, b in product(range(2), repeat=2):
            def corr(v, w):
                return (v[a] * complex(w[b]).conjugate()).real

            def diff(v, w):
                return -(corr(v, w)+corr(w, v))

            d = tuple(c-e for c, e in zip(y, x))
            assert corr(d, d) == diff(y, x)-(diff(y, y)+diff(x, x))/2
    print("Time differences, reflection rule and mixed entries", 4*len(vectors)**2)


if __name__ == "__main__":
    spatial_design()
    two_event_rule()
    three_site_symbol()
    index_bounds()
    for window in ((-7, 5), (-7, 4), (-6, 4)):
        check_interval(*window)
