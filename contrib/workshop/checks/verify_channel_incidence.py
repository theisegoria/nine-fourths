# SPDX-License-Identifier: MIT
"""Exact finite checks for the matrix-entry incidence inequalities."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb


if not __debug__:
    raise SystemExit("Run without -O to enable the checks.")


def cells(n):
    return set(product(range(n), repeat=2))


def subsets(values):
    values = sorted(values)
    for r in range(len(values)+1):
        for subset in combinations(values, r):
            yield set(subset)


def schoolbook(n):
    return [({(i, j): 1}, {(j, k): 1}, {(k, i): 1})
            for i, j, k in product(range(n), repeat=3)]


def strassen():
    # U, V, W as printed in Unification/NineFourthsTime.lean, rows first.
    # Transpose W from output coordinates to the trace(ABC) convention.
    u = [(1,0,0,1), (0,0,1,1), (1,0,0,0), (0,0,0,1),
         (1,1,0,0), (-1,0,1,0), (0,1,0,-1)]
    v = [(1,0,0,1), (1,0,0,0), (0,1,0,-1), (-1,0,1,0),
         (0,0,0,1), (1,1,0,0), (0,0,1,1)]
    w = [(1,0,0,1), (0,0,1,-1), (0,1,0,1), (1,0,1,0),
         (-1,1,0,0), (0,0,0,1), (1,0,0,0)]

    def table(row, transpose=False):
        return {(t % 2, t // 2) if transpose else divmod(t, 2): c
                for t, c in enumerate(row) if c}
    return [(table(a), table(b), table(c, True)) for a, b, c in zip(u, v, w)]


def tensor_product(bank, other, side):
    def kron(a, b):
        return {(side*i+k, side*j+l): x*y
                for (i,j), x in a.items() for (k,l), y in b.items()}
    return [tuple(kron(a, b) for a, b in zip(t, s))
            for t in bank for s in other]


def coefficients(bank):
    terms = Counter()
    for u, v, w in bank:
        for (e, a), (f, b), (g, c) in product(u.items(), v.items(), w.items()):
            terms[e, f, g] += a*b*c
    return {p: x for p, x in terms.items() if x}


def rank(vectors):
    """Fraction-free elimination over the rationals on sparse integer rows."""
    pivots = {}
    for vector in vectors:
        row = dict(vector)
        while row:
            col = min(row)
            if col not in pivots:
                pivots[col] = row
                break
            q = pivots[col]
            reduced = {j: q[col]*row.get(j, 0)-row[col]*q.get(j, 0)
                       for j in row.keys() | q.keys()}
            row = {j: v for j, v in reduced.items() if v}
    return len(pivots)


def incidences(n, bank):
    return {e: {t for t, (u, _, _) in enumerate(bank) if e in u}
            for e in cells(n)}


def verify_rectangle(n, bank, supports):
    """Every F, rectangle, marking and permutation at n=2, p=1/2."""
    cases = 0
    for f in subsets(cells(n)):
        totals = Counter()
        for i, j in product(subsets(range(n)), repeat=2):
            box = set(product(i, j))
            weight = 2**(len(i)+len(j))  # denominator 3**(2*n)
            left = [{e: a for e, a in v.items() if e[0] in j}
                    for _, v, _ in bank]
            right = [{e: a for e, a in w.items() if e[1] in i}
                     for _, _, w in bank]
            for marks in subsets(f):
                free = set(range(len(bank)))
                charge = 0
                for e in sorted(marks-box):
                    group = supports[e] & free
                    charge += len(supports[e])-n
                    leakage = min(rank(t[r] for r in group)
                                  for t in (left, right))
                    assert leakage <= len(supports[e])-n
                    free -= group
                for pi in permutations(range(n)):
                    active = f & box & set(enumerate(pi))
                    live = free.intersection(set().union(*(supports[e] for e in active)))
                    floor = n*len(active)
                    assert floor <= charge+len(live)
                    totals["mass"] += weight
                    totals["rank"] += weight*floor
                    totals["charge"] += weight*charge
                    totals["unassigned"] += weight*len(live)
                    cases += 1
        mass = totals["mass"]
        excess = sum(len(supports[e])-n for e in f)
        assert 9*totals["rank"] == 4*len(f)*mass
        assert 18*totals["charge"] == 5*excess*mass
        assert n*totals["unassigned"] <= 2*len(bank)*mass
    return cases


def verify(n, bank, budget, tight):
    target = {((i,j), (j,k), (k,i)): 1 for i, j, k in product(range(n), repeat=3)}
    assert coefficients(bank) == target
    cases = 0
    for _ in range(3):
        s = incidences(n, bank)
        delta = {e: len(v)-n for e, v in s.items()}
        assert min(delta.values()) >= 0
        assert sum(not r for r in delta.values()) == tight
        assert tight*n <= len(bank)
        assert sum(len(u) for u, _, _ in bank) == sum(map(len, s.values())) == budget
        assert budget >= n**3+max(0, n*n-len(bank)//n)
        for e, f in combinations(s, 2):
            assert len(s[e] & s[f]) <= delta[e]+delta[f]
        for e, active in s.items():
            dims = [rank(bank[t][axis] for t in active) for axis in (1, 2)]
            assert min(dims) >= n and sum(dims) <= 2*n+delta[e]
        if n == 2:
            cases += verify_rectangle(n, bank, s)
        bank = [(v, w, u) for u, v, w in bank]
    print(f"n={n} d={len(bank)} budget={budget} tight={tight} "
          f"rectangle cases={cases}")


def approximate():
    # Deleting distinct schoolbook terms loses exactly their coefficient mass.
    base = schoolbook(2)
    exact = coefficients(base)
    for keep in subsets(range(8)):
        actual = coefficients([base[t] for t in keep])
        assert sum((1-actual.get(e, 0))**2 for e in exact) == 8-len(keep)

    # Share terms for entries (0,0) and (1,0), common inner value k=0.
    # Double all output vectors to represent the approximation integrally.
    bank = [(u, v, {e: 2 for e in w}) for u, v, w in base if (0, 0) not in v]
    bank.append(({(0, 0): 1, (1, 0): 1}, {(0, 0): 1}, {(0, 0): 1, (0, 1): 1}))
    actual = coefficients(bank)
    supports = incidences(2, bank)
    assert all(len(s) == 2 for s in supports.values())
    assert len(supports[0, 0] & supports[1, 0]) == 1
    for e in cells(2):
        err = {(f, g): 2*exact.get((e, f, g), 0)-actual.get((e, f, g), 0)
               for f, g in product(cells(2), repeat=2)}
        # At most one nonzero row, hence squared operator = squared Frobenius.
        assert all(f == (0, 0) for (f, _), x in err.items() if x)
        assert sum(x*x for x in err.values()) == (2 if e[1] == 0 else 0)


def main():
    for n in (1, 2, 3):
        verify(n, schoolbook(n), n**3, n**2)
    bank = schoolbook(1)
    for level in (1, 2, 3):
        bank = tensor_product(bank, strassen(), 2)
        verify(2**level, bank, 12**level, 2**level)
    for m in range(129):
        assert 4*3**m >= (4+m*m)*2**m
    for k in range(129):
        assert sum(comb(k+1, z+1) for z in range(k+1)) == 2**(k+1)-1
    approximate()
    print("PASS exact integer checks on all three legs and approximation examples")


if __name__ == "__main__":
    main()
