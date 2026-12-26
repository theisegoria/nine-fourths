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
