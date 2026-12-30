# SPDX-License-Identifier: MIT
"""Exact finite checks for the local matrix and Fourier vertex comparison.

Integer determinants test the pivot proof. Modular rank is used only to
certify lower bounds on selected integer matrices. The Fourier interpolation
check is a separate finite-field regression, not a real-valued simulation.
"""

from itertools import permutations, product
from math import isqrt, prod
from random import Random


if not __debug__:
    raise SystemExit("Run without -O to enable the checks.")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def cross(x, y):
    return tuple(x[i - 2] * y[i - 1] - x[i - 1] * y[i - 2] for i in range(3))


def add(p, q):
    return tuple(a + b for a, b in zip(p, q))


def sub(p, q):
    return tuple(a - b for a, b in zip(p, q))


def tangent(p, v):
    """Integer multiple of P_p v at nonzero p."""
    return tuple((dot(p, p) or 1) * x - dot(p, v) * y for x, y in zip(v, p))


def waves(widths):
    return list(product(*(range(-k, k + 1) for k in widths)))


E = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
ZERO = (0, 0, 0)


def plane_basis(p):
    if p == ZERO:
        return E
    h = next(cross(p, e) for e in E if cross(p, e) != ZERO)
    return h, cross(p, h)


def block(p, q, u, v, c):
    """Contraction divided by i. Inputs and test are already transverse."""
    assert not (dot(u, p) or dot(v, q) or dot(c, add(p, q)))
    return dot(u, q) * dot(v, c) + dot(v, p) * dot(u, c)


def pivot_check():
    count = 0
    for widths in [(k,) * 3 for k in (1, 2, 3)] + [(1, 2, 4)]:
        box = set(waves(widths))
        for r in box - {ZERO}:
            sizes = [2 * k + 1 - abs(x) for x, k in zip(r, widths)]
            for c in (*plane_basis(r), add(*plane_basis(r))):
                z = cross(c, r)
                j = next(i for i in range(3) if z[i])
                ok = 0
                for p in box:
                    q = sub(r, p)
                    if q not in box or not dot(p, z):
                        continue
                    a, b, h = tangent(p, r), tangent(q, r), cross(r, p)
                    assert dot(h, c) == dot(p, z) != 0
                    ab = block(p, q, a, b, c)
                    ah = block(p, q, a, h, c)
                    hb = block(p, q, h, b, c)
                    hh = block(p, q, h, h, c)
                    det = ab * hh - ah * hb
                    assert det == -dot(a, r) * dot(b, r) * dot(c, h) ** 2 < 0
                    ok += 1
                assert ok >= prod(sizes) // sizes[j] * (sizes[j] - 1)
                count += 1
    return count


def rank_mod(rows, prime=1000003):
    """Row elimination, independent of the lexicographic minor."""
    pivots = {}
    for row in rows:
        row = [x % prime for x in row]
        for i in range(len(row)):
            if not row[i]:
                continue
            if i in pivots:
                f = row[i]
                row = [(x - f * y) % prime for x, y in zip(row, pivots[i])]
                continue
            g = pow(row[i], -1, prime)
            pivots[i] = [(g * x) % prime for x in row]
            break
    return len(pivots)


def full_checks(rng):
    box = waves((1, 1, 1))
    atoms = [(p, a) for p in box for a in plane_basis(p)]
    corner = (1, 1, 1)
    tests = [{r: plane_basis(r)[0]} for r in box if r != ZERO]
    tests += [{r: tangent(r, tuple(rng.randrange(-2, 3) for _ in E))
               for r in box if r != ZERO} for _ in range(4)]
    # A conjugate pair is an admissible real reading. The mean always vanishes.
    tests += [{corner: (1, -1, 0), (-1, -1, -1): (1, -1, 0)}]
    for test in tests:
        m = [[block(p, q, a, b, test.get(add(p, q), ZERO))
              for q, b in atoms] for p, a in atoms]
        assert rank_mod(m) >= 8
        if len(test) == 1 and corner in test:
            assert rank_mod(m) <= 16
    assert all(block(p, sub(ZERO, p), a, b, E[0]) == 0
               for p, a in atoms for b in plane_basis(sub(ZERO, p)))
    # Independent first-input check for the unrestricted ordered law.
    for u in [{p: E[0]} for p in box] + [{p: (1, 2, 3) for p in box}]:
        m = [[dot(q, u.get(sub(r, q), ZERO)) * tangent(r, e)[j]
              for q in box for e in E] for r in box for j in range(3)]
        assert rank_mod(m) >= 8
    # A small inactive-overlap cutoff can instead carry an isolated rank-two output.
    small = [ZERO, E[0], (-1, 0, 0)]
    atoms = [(p, a) for p in small for a in plane_basis(p)]
    u = {E[0]: E[1]}
    assert rank_mod([[block(p, q, a, b, u.get(add(p, q), ZERO))
                      for q, b in atoms] for p, a in atoms]) == 2
    return len(tests), len(box) + 1


# The following prime has roots of unity of the orders used below.
P = 20161
GENERATOR = 13


def inv(x):
    return pow(x, -1, P)


def phase(x, k, side):
    return pow(GENERATOR, dot(x, k) * ((P - 1) // side) % (P - 1), P)


def probe(x):
    a, b, c = x
    return a, b, c, a + b, a + c, b + c


def measured(a, b):
    x, y, z, u, v, w = (i*j for i, j in zip(probe(a), probe(b)))
    return (2*x, u-x-y, v-x-z), (u-x-y, 2*y, w-y-z), (v-x-z, w-y-z, 2*z)


def packet_check(rng):
    # h=(1,1,1), K=5. All phases have period 3 on the retained grid.
    m, K = 3, 5
    side = 3*K + 1
    assert (P-1) % (m * side) == 0 and (P-1) % (3*K) == 0
    assert all(pow(GENERATOR, (P-1)//q, P) != 1 for q in (2, 3, 5, 7))
    grid = list(product(range(m), repeat=3))
    kept = [s for s in grid if s[2]]
    inputs = [{s: rng.randrange(1, P) for s in kept} for _ in range(2)]
    fields = []
    for which, u in enumerate(inputs):
        for x, y in product(range(m), repeat=2):
            u[x, y, 0] = -sum(u[x, y, j] for j in range(1, m)) % P
        field = {}
        for p in waves((1, 1, 1)):
            f = sum(u[t] * phase(t, sub(ZERO, p), m) for t in grid) * inv(m**3) % P
            if p[2] == 0:
                assert not f
                continue
            z = -p[which] * inv(p[2]) * f % P
            for offset in ([0, m, -m] if which else [0]):
                weight = (inv(m*m) if not offset else -inv(2*m*m)) if which else 1
                w = add(p, (offset, 0, 0))
                field[w] = tuple(weight * x % P for x in ((0, f, z) if which else (f, 0, z)))
                assert not dot(w, field[w]) % P
        fields.append(field)
    # Evaluate the ordered terms directly. Curl eliminates pressure.
    curl = {}
    for p, a in fields[0].items():
        for q, b in fields[1].items():
            r = add(p, q)
            assert max(map(abs, r)) <= K
            v = tuple((dot(r, a)*y + dot(r, b)*x) % P for x, y in zip(a, b))
            assert tuple(sum(r[i]*measured(a, b)[i][j] for i in range(3)) % P
                         for j in range(3)) == v
            curl[r] = (curl.get(r, 0) - cross(r, v)[2]) % P
    for s in kept:
        value = sum(phase(s, r, m)*v for r, v in curl.items())
        assert value % P == inputs[0][s]*inputs[1][s] % P
    # Independent check using the padded grid, then global analysis and curl.
    active = list(curl)
    sampled = dict.fromkeys(active, 0)
    for s in product(range(side), repeat=3):
        pair = []
        for field in fields:
            vals = [(phase(s, p, side), v) for p, v in field.items()]
            pair.append(tuple(sum(z*v[j] for z, v in vals) % P for j in range(3)))
        flux = measured(*pair)
        for r in active:
            symbol = r[1]*dot(r, flux[0]) - r[0]*dot(r, flux[1])
            sampled[r] += symbol * phase(s, sub(ZERO, r), side)
    assert all(sampled[r] % P == side**3 * curl[r] % P for r in active)
    # Shrinking to 3K aliases a nonzero transverse coefficient at r.
    p, q, r = (K, 0, 0), (K, 1, 0), (-K, 1, 0)
    gap = sub(add(p, q), r)
    assert dot(p, E[1]) == dot(q, E[2]) == dot(r, E[2]) == 0
    assert cross(r, E[2]) != ZERO and dot(r, E[1]) == 1
    for length, expected in ((3*K, 3*K), (side, 0)):
        assert sum(phase((x, 0, 0), gap, length)
                   for x in range(length)) % P == expected
    return len(kept), len(curl)


def line_sort(values, labels):
    """Return the data after adjacent swaps prescribed by fixed destination labels."""
    row = list(zip(labels, values))
    for t in range(len(row)):
        for i in range(t % 2, len(row)-1, 2):
            if row[i][0] > row[i+1][0]:
                row[i], row[i+1] = row[i+1], row[i]
    assert [x for x, _ in row] == list(range(len(row)))
    return [x for _, x in row]


def line_map(x, coefficients):
    """Compute a dense linear map by two odd-even reversals."""
    row = [[i, v, v * coefficients[i][i]] for i, v in enumerate(x)]
    for t in range(len(row)):
        for i in range(t % 2, len(row)-1, 2):
            a, b = row[i], row[i+1]
            a[2] += coefficients[a[0]][b[0]] * b[1]
            b[2] += coefficients[b[0]][a[0]] * a[1]
            row[i], row[i+1] = b, a
    assert [v[0] for v in row] == list(reversed(range(len(row))))
    return line_sort([v[2] for v in row], [v[0] for v in row])


def route(packets, m, d):
    """Route (destination, original source) by a line matching decomposition."""
    if d == 1:
        line = [packets[x,] for x in range(m)]
        data = line_sort(line, [to[0] for to, _ in line])
        return {(x,): v for x, v in enumerate(data)}
    lines = list(product(range(m), repeat=d-1))
    edges = {a: list(range(m)) for a in lines}
    colors = {}
    for color in range(m):
        matching = {}

        def augment(a, seen):
            for i in edges[a]:
                b = packets[(i, *a)][0][1:]
                if b not in seen:
                    seen.add(b)
                    if b not in matching or augment(matching[b][0], seen):
                        matching[b] = (a, i)
                        return True
            return False

        assert all(augment(a, set()) for a in lines)
        for a, i in matching.values():
            colors[i, a] = color
            edges[a].remove(i)
    first = {}
    for a in lines:
        ordered = line_sort([packets[(i, *a)] for i in range(m)],
                            [colors[i, a] for i in range(m)])
        for i, value in enumerate(ordered):
            first[i, a] = value
    middle = {}
    for i in range(m):
        sliced = {a: (first[i, a][0][1:], first[i, a]) for a in lines}
        for b, (_, payload) in route(sliced, m, d-1).items():
            middle[i, b] = payload
    out = {}
    for b in lines:
        data = line_sort([middle[i, b] for i in range(m)],
                         [middle[i, b][0][0] for i in range(m)])
        for i, value in enumerate(data):
            out[(i, *b)] = value
    return out


def check_routes(rng):
    count = 0
    for m in range(1, 8):
        for labels in permutations(range(m)):
            assert line_sort(labels, labels) == list(range(m))
            count += 1
        x = [rng.randrange(P) for _ in range(m)]
        a = [[rng.randrange(P) for _ in range(m)] for _ in range(m)]
        assert line_map(x, a) == [dot(z, x) for z in a]
    for d, m in product(range(2, 5), range(1, 6)):
        mesh = list(product(range(m), repeat=d))
        for _ in range(5):
            order = rng.sample(mesh, len(mesh))
            plan = {a: (b, a) for a, b in zip(mesh, order)}
            result = route(plan, m, d)
            assert all(result[b] == (b, a) for a, b in zip(mesh, order))
            count += 1
    return count


# Row-major 2x2 entries. Compare NineFourthsTime.strassenU/V/W.
STRASSEN = [
    ((1, 0, 0, 1), (1, 0, 0, 1), (1, 0, 0, 1)),
    ((0, 0, 1, 1), (1, 0, 0, 0), (0, 0, 1, -1)),
    ((1, 0, 0, 0), (0, 1, 0, -1), (0, 1, 0, 1)),
    ((0, 0, 0, 1), (-1, 0, 1, 0), (1, 0, 1, 0)),
    ((1, 1, 0, 0), (0, 0, 0, 1), (-1, 1, 0, 0)),
    ((-1, 0, 1, 0), (1, 1, 0, 0), (0, 0, 0, 1)),
    ((0, 1, 0, -1), (0, 0, 1, 1), (1, 0, 0, 0)),
]


def matrix_checks(rng):
    legs = range(4)
    for a, b, c in product(legs, repeat=3):
        coeff = sum(u[a] * v[b] * w[c] for u, v, w in STRASSEN)
        assert coeff == int(a % 2 == b//2 and c == 2*(a//2) + b % 2)
    # Each of the 7^d dedicated leaves computes its two encoded scalars.
    for d in (1, 2, 3):
        n = 2**d
        a, b = [[rng.randrange(-5, 6) for _ in range(n*n)] for _ in range(2)]
        c = [0]*(n*n)
        pairs = [[2*(i >> t & 1) + (j >> t & 1) for t in range(d)]
                 for i, j in product(range(n), repeat=2)]
        for scheme in product(STRASSEN, repeat=d):
            u, v, w = [[prod(t[j][s] for t, s in zip(scheme, word))
                        for word in pairs] for j in range(3)]
            assert any(u) and any(v) and any(w)
            value = dot(a, u) * dot(b, v)
            c = [z+value*t for z, t in zip(c, w)]
        expected = [sum(a[i*n+k]*b[k*n+j] for k in range(n))
                    for i, j in product(range(n), repeat=2)]
        assert c == expected
    # Per-site product counts, storage and latency in batched recursions.
    for d, s in product((1, 2, 3), (5, 6, 7)):
        q, base = 2**d, 7**d
        b = (base + s**d-1)//s**d
        time, slots = 1, 3
        for k in range(1, 7):
            time = b*time + s**k
            slots = 3*q**(2*k) + s**d*slots
            assert (b*s**d)**k >= base**k
            assert slots*(s**d-q*q) <= 3*s**(d*(k+1))
            assert time <= (k+1)*max(b, s)**k


def check_reverse():
    digits = list(product(range(3), repeat=3))
    good = [1+sum(a*6**j for j, a in enumerate(v)) for v in digits if dot(v, v) == 5]
    assert len(good) == 6

    def paths(S):
        starts = range(1, max(S)+1)
        left = {(x, x+s) for x, s in product(starts, S)}
        right = {(x+s, x+2*s) for x, s in product(starts, S)}
        return all(sum((x+t, x+2*s) in right and (x, x+t) in left for t in S) == 1
                   for x, s in product(starts, S))

    assert paths(good)
    assert not paths([1, 2, 3])


if __name__ == "__main__":
    assert all(p % i for p in (P, 1000003) for i in range(2, isqrt(p)+1))
    rng = Random(415202)
    print(f"verified {pivot_check()} transverse pivot counts")
    sym, ordered = full_checks(rng)
    print(f"verified {sym} full symmetric output and {ordered} ordered input contractions")
    channels, modes = packet_check(rng)
    print(f"verified {channels} retained products and {modes} candidate curl modes")
    print(f"verified {check_routes(rng)} line and mesh permutation routes")
    matrix_checks(rng)
    check_reverse()
    print("verified Strassen powers 1–3, reuse budgets and reverse channel selection")
