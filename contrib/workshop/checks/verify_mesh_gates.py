# SPDX-License-Identifier: MIT
"""Finite checks for MESH_GATES.md. Python standard library only."""

from fractions import Fraction as F
from itertools import product
from random import Random


if not __debug__:
    raise SystemExit('Run with assertions enabled')


def inner(a, b):
    assert len(a) == len(b)
    return sum(x * y for x, y in zip(a, b))


def path_test(n):
    """Compute mixed derivatives by cutting paths, check directly against AB.

    The inputs use a cancellable gauge c=1+A_00+B_00. Each product is
    evaluated as (c*A_ik)*(B_kj/c), so nonlinear gates feed one another.
    Repeated edges into abs(0) put its argument on a singular set at
    every input. Its composite derivative must be zero.
    """
    indices = range(n)
    d = n * n
    values = list(map(F, range(1, 2 * d + 2)))
    parents = [()] * len(values)
    identity = [tuple(F(i == j) for j in range(2 * d)) for i in range(2 * d + 1)]
    gradients = identity.copy()
    local = [()] * len(values)
    slopes = [()] * len(values)

    def add(kind, left, right):
        a, b = values[left], values[right]
        ga, gb = gradients[left], gradients[right]
        if kind == "+":
            val, first, second = a + b, (1, 1), ()
        elif kind == "*":
            val, first, second = a * b, (b, a), (gb[:d], ga[:d])
        elif kind == "/":
            val, first = a / b, (1 / b, -a / b**2)
            second = ([-x / b**2 for x in gb[:d]],
                      [(2 * a * y - b * x) / b**3 for x, y in zip(ga[:d], gb[:d])])
        else:
            assert kind == "absdiff" and left == right
            val, first, second = abs(a - b), (0, 0), ([0] * d, [0] * d)
        values.append(val)
        gradients.append(tuple(first[0] * x + first[1] * y for x, y in zip(ga, gb)))
        parents.append((left, right))
        local.append(first)
        slopes.append(second)
        return len(values) - 1

    c = add("+", add("+", 0, d), 2 * d)
    aa = [add("*", c, i) for i in range(d)]
    bb = [add("/", d + i, c) for i in range(d)]
    zero = add("absdiff", aa[0], aa[0])
    outputs = []
    for i, j in product(indices, repeat=2):
        z = zero
        for k in indices:
            z = add("+", z, add("*", aa[n * i + k], bb[n * k + j]))
        outputs.append(z)
        assert values[z] == sum(values[n * i + k] * values[d + n * k + j]
                                for k in indices)
        assert gradients[z][d:] == tuple(values[n * i + k] if l == j else 0
                                         for k, l in product(indices, repeat=2))
    for i, j in product(indices, repeat=2):
        out = outputs[n * i + j]
        downstream = [F(0)] * len(values)
        downstream[out] = F(1)
        mixed = [[F(0)] * d for _ in range(d)]
        for g in reversed(range(len(values))):
            for e, tail in enumerate(parents[g]):
                downstream[tail] += downstream[g] * local[g][e]
                if slopes[g] and downstream[g]:
                    for l, u in enumerate(slopes[g][e]):
                        if u:
                            for k, v in enumerate(gradients[tail][d:]):
                                mixed[l][k] += u * v * downstream[g]
        for r, k, l, s in product(indices, repeat=4):
            assert mixed[r * n + k][l * n + s] == (r == i and k == l and s == j)
    return d**3


def grid_probability():
    """Enumerate every good-set pattern on a 2 by 3 product space."""
    cells = list(product(range(2), range(3)))
    grids = [list(product(x, y)) for x in product(range(2), repeat=2)
             for y in product(range(3), repeat=2)]
    for mask in range(1 << len(cells)):
        good = {c for j, c in enumerate(cells) if mask >> j & 1}
        count = sum(all(pt in good for pt in grid) for grid in grids)
        assert F(count, len(grids)) >= F(len(good), len(cells)) ** 4
    return 1 << len(cells)


def grid_directions():
    """Exact orthogonal projections with dependent rows and bad samples."""
    rng = Random(1157)
    total = 0
    for h in (1, 2, 3):
        p = 2
        m = 2 * p * h + 1
        good = set(product(range(m), repeat=p))
        for i, line in product(range(p), range(m)):
            rows = [[F(rng.randrange(-2, 3)) for _ in range(m)] for _ in range(h)]
            if line % 2 == 0:
                rows[0] = [F(j == line) for j in range(m)]
            if h > 1 and line % 3 == 0:
                rows[-1] = rows[0]
            basis = []
            for row in rows:
                u = row
                for b in basis:
                    c = inner(u, b) / inner(b, b)
                    u = [x - c * y for x, y in zip(u, b)]
                if any(u):
                    basis.append(u)
            lost = F(0)
            for j in range(m):
                u = [F(k == j) for k in range(m)]
                for b in basis:
                    c = b[j] / inner(b, b)
                    u = [x - c * y for x, y in zip(u, b)]
                lost += 1 - u[j]
                assert inner(u, u) == u[j]
                if u[j] < F(1, 2):
                    good.discard((line, j) if i else (j, line))
                    continue
                v = [x / u[j] for x in u]
                assert v[j] == 1 and inner(v, v) <= 2
                assert all(inner(v, row) == 0 for row in rows)
                total += 1
            assert lost == len(basis) <= h
        assert len(good) >= m**p - 2 * p * h * m**(p - 1) > 0
    return total


def geometry():
    sites = {(0, 0): -2, (1, 1): 2, (0, 1): 0, (1, 0): 0}
    for i, j, k in product(range(2), repeat=3):
        assert abs(sites[i, j] - (2 * i - 1)) <= 1
        assert abs(sites[i, j] - (2 * j - 1)) <= 1
    assert max(sites.values()) - min(sites.values()) == 4
    for r in range(13):
        ball = set()
        for x, y, z in product(range(-r, r + 1), repeat=3):
            signed = x + y + z, x - y - z, y - z - x, z - x - y
            assert sum(signed) == 0 and len({v % 2 for v in signed}) == 1
            assert max(map(abs, signed)) == abs(x) + abs(y) + abs(z)
            if max(map(abs, signed)) <= r:
                ball.add(signed)
        assert len(ball) == 1 + 2 * r + 2 * r * (r + 1) * (2 * r + 1) // 3
        assert len(ball) == sum((2 * m**3 + m) // 3 for m in (r, r + 1))


def jacobians():
    """Two square gates approach the B-Jacobian of a rank-three tensor."""
    count = 0
    for j in (0, 1, 5, 10):
        t = F(1, 2**j)
        for a, c, b, d in product((-1, 0, 1), repeat=4):
            def gate(s, x, y):
                return (a+s*c + t*(x+s*y))**2/(2*t)
            for s in (F(0), t):
                u = a+s*c+t*(b+s*d)
                assert (gate(s,b+1,d)-gate(s,b-1,d))/2 == u
                assert (gate(s,b,d+1)-gate(s,b,d-1))/2 == s*u
            u0, ut = a+t*b, a+t*c+t*(b+t*d)
            row = ((ut-u0)/t, ut)
            assert row == (c+t*d, a+t*b+t*(c+t*d))
            assert max(abs(row[0]-c), abs(row[1]-a), abs(u0-a)) <= 3*t
            assert ((a+t*c)*(b+t*d)-a*b)/t == c*b+a*d+t*c*d
            count += 1
    return count


def coding():
    """One row times one column, four independently rounded entries."""
    count = 0
    for m in (2, 3, 4):
        table = {}
        for digits in product(range(m), repeat=4):
            code = sum(d * m**j for j, d in enumerate(digits))
            table[code] = F(inner(digits[:2], digits[2:]), m**2)
        assert len(table) == m**4
        for k in product(range(2 * m), repeat=4):
            x = [F(2 * j + 1, 4 * m) for j in k]
            code = sum((v * m // 1) * m**j for j, v in enumerate(x))
            assert abs(table[code] - inner(x[:2], x[2:])) <= F(4, m)
            count += 1
    return count


if __name__ == "__main__":
    print("PASS rank-three Jacobian limit", jacobians())
    print("PASS mixed tensor entries", sum(path_test(n) for n in range(1, 4)))
    print("PASS grid probability patterns", grid_probability())
    print("PASS projected sample directions", grid_directions())
    geometry()
    print("PASS diameter witness and 13 Manhattan balls")
    print("PASS quantized samples outside transitions", coding())
