"""Euler-Zeitlin differential ranks. Run with Python 3 and SymPy, assertions enabled."""
from itertools import product
from math import isqrt
from verify_one_evaluation_rank import add, casimir, comm, flat, rank, scal, spin, unit

PRIME = 2521  # 1 modulo lcm(2,..., 8)


def coefficient(i, j):
    return ((17*i + 31*j + 7*i*j + 11)**3 % 101) - 50


def sphere(n):
    lap = casimir(n)
    basis = [unit(n, i, j) for i, j in product(range(n), repeat=2) if i != j]
    basis += [add(unit(n, i, i), unit(n, n-1, n-1), -1) for i in range(n-1)]
    p = [[coefficient(i, j) for j in range(n)] for i in range(n)]
    p[-1][-1] -= sum(p[i][i] for i in range(n))
    w = lap(p)
    assert sum(p[i][i] for i in range(n)) == 0
    generators = spin(n)
    if n == 2:
        assert all(lap(h) == scal(2, h) for h in basis)
    assert rank([flat(g) for g in generators]) == 3
    assert rank([flat(lap(h)) for h in basis]) == n*n-1
    rows = []
    for h in basis:
        d = add(comm(h, w), comm(p, lap(h)))
        plus, minus = add(p, h), add(p, h, -1)
        assert scal(2, d) == add(comm(plus, lap(plus)), comm(minus, lap(minus)), -1)
        assert all(sum(g[i][j]*d[j][i] for i, j in product(range(n), repeat=2)) == 0
                   for g in generators)
        rows.append(flat(d))
    return rank(rows)


def rank_mod(rows):
    pivots = {}
    for row in rows:
        for k in sorted(pivots):
            if row[k]:
                row = [(x-row[k]*y) % PRIME for x, y in zip(row, pivots[k])]
        if any(row):
            k = next(i for i, x in enumerate(row) if x)
            inv = pow(row[k], -1, PRIME)
            pivots[k] = [x*inv % PRIME for x in row]
    return len(pivots)


def torus(n, centred):
    q = next(x for x in range(2, PRIME) if pow(x, n, PRIME) == 1 and
             all(pow(x, k, PRIME) != 1 for k in range(1, n)))
    modes = list(product(range(n), repeat=2))[1:]
    def symbol(a):
        return min(a, n - a)**2 if centred else 2-pow(q, a, PRIME)-pow(q, -a, PRIME)
    lam = {(a, b): (symbol(a)+symbol(b)) % PRIME for a, b in modes}
    assert all(lam.values())
    p = {m: 1 + coefficient(*m) for m in modes}

    def field(x):
        # Independent matrix evaluation using U^a V^b e_j = q^(a(j+b)) e_(j+b).
        def matrix(weight):
            return [[sum(x[a, b]*weight[a, b]*pow(q, a*i, PRIME)
                         for a, b in modes if (i-j) % n == b) % PRIME
                     for j in range(n)] for i in range(n)]
        return [v % PRIME for v in flat(comm(matrix(dict.fromkeys(modes, 1)), matrix(lam)))]

    rows = []
    for a, b in modes:
        row = dict.fromkeys(modes, 0)
        for c, d in modes:
            out = ((a+c) % n, (b+d) % n)
            value = p[c, d]*(lam[c, d]-lam[a, b])*(pow(q, -b*c, PRIME)-pow(q, -d*a, PRIME))
            row[out] = value % PRIME
        assert row.get((0, 0), 0) == 0
        rows.append([row[m] for m in modes])
        plus, minus = p.copy(), p.copy()
        plus[a, b] += 1
        minus[a, b] -= 1
        diff = [(u-v) % PRIME for u, v in zip(field(plus), field(minus))]
        expected = [sum(2*row[r, s]*pow(q, r*i, PRIME) for r, s in modes if (i-j)%n == s)
                    % PRIME for i, j in product(range(n), repeat=2)]
        assert diff == expected
    return rank_mod(rows)


def cyclotomic_rank(n, centred):
    """Independent characteristic-zero check for the deficient small cases."""
    from sympy import QQ
    from sympy.polys.matrices import DomainMatrix

    K = QQ.cyclotomic_field(n)
    q = K.unit
    modes = list(product(range(n), repeat=2))[1:]
    def symbol(i):
        if centred:
            return K.convert(min(i, n-i)**2)
        return K.convert(2) - q**i - q**((-i) % n)

    rows = []
    for a, b in modes:
        row = []
        for i, j in modes:
            c, d = (i-a) % n, (j-b) % n
            delta = symbol(c)+symbol(d)-symbol(a)-symbol(b)
            phase = q**((-b*c) % n) - q**((-d*a) % n)
            row.append(K.convert(1 + coefficient(c, d))*delta*phase)
        rows.append(row)
    return DomainMatrix(rows, (len(rows), len(rows)), K).rank()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    assert all(PRIME % k for k in range(2, isqrt(PRIME)+1))
    print("N sphere double centred")
    for n in range(2, 9):
        s = sphere(n)
        assert s == n*n-4
        ranks = []
        for centred in (False, True):
            r = torus(n, centred)
            assert r == n*n-1-int(n <= 3 or (n == 4 and not centred))
            if n <= 4:
                assert cyclotomic_rank(n, centred) == r
            ranks.append(r)
        print(n, s, *ranks)
