# SPDX-License-Identifier: MIT
"""Small exact tests for the trace efficacy, compression and repair proofs."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod

if not __debug__:
    raise SystemExit("Run without -O so that assertions execute.")

# Coordinates (i,i',k,k',j,j'), whole legs X=(0,2), Y=(3,4), Z=(5,1).
AXES = range(3)
LEGS = ((0, 2), (3, 4), (5, 1))
BITS = tuple(product(range(2), repeat=6))
T = {x: 1 for x in BITS if x[::2] == x[1::2]}
Z = {(0, 1, 0, 1, 0, 0): 4, (1, 1, 1, 1, 0, 0): 3,
     (0, 0, 0, 0, 1, 1): -2, (1, 0, 0, 1, 0, 0): 5,
     (1, 1, 0, 1, 1, 0): -1, (0, 1, 1, 1, 1, 1): -3}


def combine(*terms):
    out = defaultdict(int)
    for scalar, a in terms:
        for x, v in a.items():
            out[x] += scalar*v
    return {x: v for x, v in out.items() if v}


def dot(a, b):
    return sum(v*b.get(x, 0) for x, v in a.items())


def norm(a):
    return dot(a, a)


def mean(terms):
    terms = list(terms)
    return combine(*((F(1, len(terms)), a) for a in terms))


def pair(a, i, matrix):
    u, v = 2*i, 2*i+1
    rows = defaultdict(int)
    for x, val in a.items():
        for b, c in product(range(2), repeat=2):
            t = val*matrix[2*b+x[u]]*matrix[2*c+x[v]]
            if t:
                rows[x[:u]+(b, c)+x[v+1:]] += t
    return {x: v for x, v in rows.items() if v}


def contract(a, axes, pin=False):
    out = defaultdict(int)
    for x, v in a.items():
        if all(x[2*i] == x[2*i+1] for i in axes):
            out[tuple(0 if j//2 in axes else z for j, z in enumerate(x))] += v
    if pin:
        return dict(out)
    return combine(*((F(1, 2**len(axes)), {
        tuple(b[j//2] if j//2 in axes else z for j, z in enumerate(x)): v
        for x, v in out.items()}) for b in product(*(
            range(2) if i in axes else range(1) for i in AXES))))


def draws():
    matrices = tuple(product((-1, 1), repeat=4))
    t = dot(T, Z)
    ys = [Z]
    for i in AXES:
        ys = [pair(a, i, m) for a in ys for m in matrices]
    expected = combine((t, T))
    assert mean(ys) == expected
    variance = F(sum(norm(combine((1, a), (-1, expected))) for a in ys), 8*len(ys))
    # Derive separately from the one-pair Gram kernel. Its centered
    # part is b*identity + swap - 2*diag at b=2, normalized by b.
    formula = upper = 0
    for mask in product((0, 1), repeat=3):
        axes = [i for i in AXES if mask[i]]
        if len(axes) == 3:
            continue
        a = contract(Z, axes, pin=True)
        total = 0
        for x, y in product(a, repeat=2):
            k = a[x]*a[y]
            for i in AXES:
                if i not in axes:
                    p, q = x[2*i:2*i+2], y[2*i:2*i+2]
                    k *= 2*(p == q)+(p == q[::-1])-2*(p == q and p[0] == p[1])
            total += k
        assert 0 <= total <= 3**(3-len(axes))*norm(a)
        formula += total
        upper += 3**(3-len(axes))*norm(a)
    assert variance == formula == 659 <= upper
    # Different signs at two ends destroy the expected diagonal.
    assert sum(s*t for s, t in product((-1, 1), repeat=2)) == 0
    # A very long i and singleton k,j. Even perfect compression of i
    # leaves two rank-one all-sign outer products.
    for b in range(2, 12):
        assert b*b-1 >= (b-1)**2


def dual():
    for mask in product((0, 1), repeat=3):
        axes = [i for i in AXES if mask[i]]
        if len(axes) not in (1, 2):
            continue
        free = [i for i in AXES if i not in axes]
        leg = [j for j in LEGS if all(t//2 in free for t in j)]
        acted = leg[0] if leg else (2*free[0],)
        h = contract(Z, axes, pin=True)
        out = defaultdict(int)
        for x, v in Z.items():
            for y in product((0, 1), repeat=len(acted)):
                z = list(x)
                w = [0]*6
                for j, u in zip(acted, y):
                    z[j] = u
                    w[j], w[j ^ 1] = x[j], u
                out[tuple(z)] += v*h.get(tuple(w), 0)
        assert dot(out, T) == norm(h)
    # Optimal per-slice scales can have either sign and can be zero.
    values = {}
    for x in BITS:
        values.setdefault((x[5], x[1]), {})[x] = Z.get(x, 0)
    best = combine(*((F(dot(a, T), norm(a)), a) for a in values.values() if norm(a)))
    assert dot(T, best) == norm(best) and norm(best) > F(dot(Z, T)**2, norm(Z))
    # Cycle *all* paired coordinates, then take a tensor power.
    u = [Z]
    for _ in range(2):
        u.append({x[2:]+x[:2]: v for x, v in u[-1].items()})
    w = {tuple(4*x[k]+2*y[k]+z[k] for k in range(6)): u[0][x]*u[1][y]*u[2][z]
         for x, y, z in product(*u)}
    assert norm(w) == norm(Z)**3
    assert sum(v for k, v in w.items() if k[::2] == k[1::2]) == dot(T, Z)**3
    for count in (1, 2):
        target = prod(norm(contract(Z, [(i+j) % 3 for j in range(count)], True))
                      for i in AXES)
        for i in AXES:
            assert norm(contract(w, [(i+j) % 3 for j in range(count)], True)) == target


SIGNED = tuple((s, 0, 0, t) if i else (0, s, t, 0)
               for i, s, t in product((0, 1), (-1, 1), (-1, 1)))


def repair():
    # Pick an actual triple of signed permutations for each correction.
    # For the small example direct enumeration beats a concentration bound.
    residual = combine((F(1, 64), Z))
    initial = norm(residual)
    images = [residual]
    for i in AXES:
        images = [pair(a, i, m) for a in images for m in SIGNED]
    for leg in LEGS:
        for x, y in product(range(4), repeat=2):
            def row(a, k):
                return {tuple(v for i, v in enumerate(key) if i not in leg): b
                        for key, b in a.items() if 2*key[leg[0]]+key[leg[1]] == k}
            assert sum(dot(row(a, x), row(a, y)) for a in images)/len(images) == (
                initial*(x == y)/4)
    assert initial <= F(8, 64)
    for step in range(5):
        rest = residual
        errors = []
        for i in AXES:
            part = contract(rest, [i])
            rest = combine((1, rest), (-1, part))
            # Reconstruct the operator on the opposite leg by reading
            # one diagonal slice. The identity A*T = part checks its order.
            leg = LEGS[(i+1) % 3]
            table = defaultdict(dict)
            for x, v in part.items():
                if x[2*i] == 0:
                    table[x[leg[0] ^ 1], x[leg[1] ^ 1]][x[leg[0]], x[leg[1]]] = v

            def apply(a):
                out = defaultdict(int)
                for x, v in a.items():
                    for y, b in table[x[leg[0]], x[leg[1]]].items():
                        z = list(x)
                        z[leg[0]], z[leg[1]] = y
                        out[tuple(z)] += v*b
                return dict(out)
            assert apply(T) == part
            err = min((apply(a) for a in images), key=norm)
            assert norm(err) <= initial*norm(part)/8
            errors.append(err)
        residual = combine((1, rest), *((-1, a) for a in errors))
        assert norm(combine((1, residual), (-1, rest))) <= initial/16**(step+1)
    for i in AXES:
        residual = combine((1, residual), (-1, contract(residual, [i], True)))
    assert 0 < norm(residual) <= 9*initial
    for i in AXES:
        assert not mean(pair(residual, i, m) for m in SIGNED)
    # h=2, sharing a draw in any proper subset of axes.
    def replica_mse(a):
        value = 0
        for mask in product((0, 1), repeat=3):
            b = a
            for i in AXES:
                if mask[i]:
                    b = mean(pair(b, i, m) for m in SIGNED)
            value += norm(b)
        return F(value, 8)
    assert replica_mse(residual) == norm(residual)/8
    bad = {x: 1-2*x[0] for x in T}
    assert not dot(bad, T) and replica_mse(bad) == F(norm(bad), 2)


if __name__ == "__main__":
    draws()
    dual()
    repair()
    print("trace: 4096 compressions, normalized variance 659; dual and cycle checks")
    print("signed-permutation repair: 5 corrections and pinning; variance 1/8 vs 1/2")
