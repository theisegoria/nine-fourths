"""Exact interval tests for FoldWindow.lean (Python 3.10+, standard library).

All signed tones below are integer multiples of log p. Measure intervals in
turns of that fundamental. The uniform integral of a nonzero integer tone
vanishes exactly when the accumulated number of turns is an integer.
"""
from fractions import Fraction
from itertools import product
from math import gcd


def resolved(tones, turns):
    """Cross-check with the actual edge orientation, not sorted totals."""
    u, v, w = tones
    edges = list(product(range(len(u)), repeat=2))
    off = 0
    for (i, s), (j, t), (k, r) in product(edges, repeat=3):
        gap = (u[i]-v[s]) + (v[j]-w[t]) + (w[k]-u[r])
        if i == r and j == s and k == t:
            assert gap == 0
            continue
        if not gap or (turns*gap).denominator != 1:
            return False
        off += 1
    assert off == len(u)**6 - len(u)**3
    return True


def check(tones):
    sums = sorted(map(sum, product(*tones)))
    gaps = [y-x for x, y in zip(sums, sums[1:])]
    if not min(gaps):
        assert not resolved(tones, Fraction(1))
        return "collision"
    # All differences have integral turns iff every successive gap does.
    # Bezout's identity gives the minimum positive interval.
    fastest = Fraction(1, gcd(*gaps))
    assert resolved(tones, fastest)
    assert not resolved(tones, fastest/2)
    cost = fastest * (sums[-1]-sums[0])
    assert cost >= len(gaps)
    assert (cost == len(gaps)) == (len(set(gaps)) == 1)
    return "attains" if cost == len(gaps) else "strict"


def test_bumps():
    # Independent exact integrations at one period. Laurent coefficient
    # extraction for 1+cos(m theta) detects a resonance even if uniform passes.
    for n in range(2, 11):
        points = range(n**3)
        for m in (1, n**3-1, n**3):
            bump = {0: Fraction(1), m: Fraction(1, 2), -m: Fraction(1, 2)}
            # One representative of every positive gap suffices by symmetry.
            off = [sum(c for k, c in bump.items() if i+k == 0) for i in points if i]
            assert max(off) == (Fraction(1, 2) if m < n**3 else 0)


def main():
    counts = dict(collision=0, strict=0, attains=0)
    for a, b, c in product(range(-6, 7), repeat=3):
        # Offset the band from zero and include negative frequencies.
        result = check(((3, 3+a), (-7, -7+b), (1, 1+c)))
        counts[result] += 1
    assert sum(counts.values()) == 13**3 and all(counts.values())
    print("Binary triples", counts)
    for n in range(2, 9):
        tones = tuple([d*i for i in range(n)] for d in (n*n, n, 1))
        assert check(tones) == "attains"
    print("Uniform optimum attained for n = 2 through 8")
    test_bumps()
    print("Nonuniform clock checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions")
    main()
