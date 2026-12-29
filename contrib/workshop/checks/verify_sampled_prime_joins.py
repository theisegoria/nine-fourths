# SPDX-License-Identifier: Apache-2.0
"""Finite exact tests of SAMPLED_PRIME_JOINS.md. Standard library, Python 3.10+."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations, product
from math import factorial, gcd, prod


def law(h, N):
    """Periodized slice law F, for resonance support of size at least two."""
    w = [abs(a) for a in h if a]
    r = len(w)
    assert r >= 2
    # Coefficients of the signed subset sum polynomial.
    signs = Counter({0: 1})
    for a in w:
        signs.subtract({j+a: v for j, v in signs.items()})
    F = [Fraction(0) for _ in range(N)]
    for q in range(1, sum(w)):
        numerator = sum(s * (q-j)**(r-1) for j, s in signs.items() if j < q)
        assert numerator > 0
        F[q % N] += Fraction(numerator, factorial(r-1) * prod(w))
    return F


def pivot_counts(h, N):
    """Independent Haar integration by unit subcells and ordered partial sums."""
    # Pick the last nonzero coefficient as pivot. Reflect negative coordinates
    # so all nonconstant terms have positive signs. Endpoints are null.
    active = [i for i, a in enumerate(h) if a]
    passive = [i for i, a in enumerate(h) if not a]
    pivot = active.pop()
    w = abs(h[pivot])
    m = len(active)
    # The fractional parts of successive partial sums are independent
    # uniforms. A descent means the final integer sum picked up a carry.
    carries = Counter(sum(a > b for a, b in zip(order, order[1:]))
                      for order in permutations(range(m)))
    out = Counter()
    domains = [range(N * abs(h[i])) for i in active]
    for idx in product(*domains):
        y = [0] * len(h)
        for i, k in zip(active, idx, strict=True):
            y[i] = k // abs(h[i])
        for d, mult in carries.items():
            for branch in range(w):
                # The sum of known terms in N-scaled units is sum(idx)+d+u,
                # with 0 < u < 1. Solve the pivot congruence modulo one turn.
                y[pivot] = ((branch*N - sum(idx) - d - 1) // w) % N
                for free in product(range(N), repeat=len(passive)):
                    for i, v in zip(passive, free, strict=True):
                        y[i] = v
                    out[tuple(N-1-v if a < 0 else v for v, a in zip(y, h, strict=True))] += mult
    assert out.total() == N**(len(h)-1) * prod(abs(a) for a in h if a) * factorial(m)
    return out


def check_relation(h, N):
    k = len(h)
    g = gcd(N, *h)
    A = sum(map(abs, h))
    B = sum(-a for a in h if a < 0)
    F = law(h, N)
    counts = pivot_counts(h, N)
    assert len(counts) == N**(k-1) * min(N, A-g)
    assert ((0,)*k in counts) == (F[B % N] > 0)
    for y in product(range(N), repeat=k):
        q = (B - sum(a*v for a, v in zip(h, y, strict=True))) % N
        assert Fraction(counts[y] * N**(k-1), counts.total()) == F[q]
    r = sum(a != 0 for a in h)
    uniform = any(a and a % N == 0 for a in h) or (N == 2*g and r % 2 == 1)
    assert (len(counts) == N**k and len(set(counts.values())) == 1) == uniform

    for mask in product((False, True), repeat=k):
        b = sum(mask)
        if not b:
            continue
        winners = defaultdict(int)
        for y, hits in counts.items():
            source = tuple(v for v, new in zip(y, mask, strict=True) if not new)
            winners[source] = max(winners[source], hits)
        new_weights = [a for a, new in zip(h, mask, strict=True) if new]
        if any(new_weights):
            ell = gcd(N, *new_weights)
            best = Fraction(g, ell * N**(b-1)) * sum(
                max(F[j::ell]) for j in range(0, ell, g))
        else:
            best = Fraction(1, N**b)
        assert best == Fraction(sum(winners.values()), counts.total())
        assert (best == 1) == (N == 1 or (b == 1 and any(new_weights) and A == 2))


def check_periods(limit):
    for d, N in product(range(1, limit+1), repeat=2):
        floor = Counter(j*N // d for j in range(d))
        reset = Counter(j*N // d if (j*N) % d else 0 for j in range(d))
        assert len(floor) == min(N, d)
        assert len(reset) == min(N, d-gcd(N,d)+1)
        assert (len(reset) == 1) == (N == 1 or N % d == 0)
        # Each shared boundary removes one hit from a cell of maximal size,
        # except the origin where the reset value was already zero.
        assert max(floor.values()) == (d+N-1)//N
        assert max(reset.values()) == (d+N-1)//N + gcd(N, d) - 1
    print(f"Rational periods passed for {limit**2} ordered period/grid pairs")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions execute")
    check_periods(100)
    done = 0
    for k, radius, grids in [(2, 6, 9), (3, 2, 6), (4, 1, 5), (5, 1, 3)]:
        for h in product(range(-radius, radius+1), repeat=k):
            if sum(a != 0 for a in h) < 2:
                continue
            for N in range(1, grids+1):
                check_relation(h, N)
                done += 1
    print(f"Slice masses, support, uniformity and all source subsets passed for {done} relation/grid pairs")
