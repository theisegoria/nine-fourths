# SPDX-License-Identifier: MIT
"""Exact finite checks for the two-way separator argument. Standard library."""

from collections import Counter, deque
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd
from random import Random


if not __debug__:
    raise SystemExit("Run without -O to enable checks.")


def dot(x, y):
    return sum(i * j for i, j in zip(x, y))


def perpendicular(x, basis):
    for y in basis:
        xy, yy = dot(x, y), dot(y, y)
        if xy:
            x = tuple(yy * i - xy * j for i, j in zip(x, y))
            g = gcd(*x) or 1
            x = tuple(i // g for i in x)
    return x


def orthogonal(rows):
    out = []
    for x in rows:
        r = perpendicular(x, out)
        if any(r):
            out.append(r)
    return out


def within(rows, space):
    return all(not any(perpendicular(x, space)) for x in rows)


def orthogonal_to(rows, space):
    return all(dot(x, y) == 0 for x in rows for y in space)


def chart(n, parent, rng):
    """One leg. Give each directed edge a rank-one linear message."""
    nodes = range(len(parent))
    neigh = [set() for _ in nodes]
    for i in nodes:
        if i:
            neigh[i].add(parent[i])
            neigh[parent[i]].add(i)
    owner = [rng.choice(nodes) for _ in range(n * n)]
    local = [[tuple(int(i == j) for j in range(n * n))
              for i, u in enumerate(owner) if u == v] for v in nodes]

    @lru_cache(None)
    def port(u, dest):
        rows = local[u] + [port(v, u) for v in sorted(neigh[u]) if v != dest]
        w = [rng.choice((-2, -1, 1, 2)) for _ in rows]
        return tuple(sum(a * x[j] for a, x in zip(w, rows)) for j in range(n*n))

    probes = [local[u] + [port(v, u) for v in sorted(neigh[u])] for u in nodes]
    subtree, s, detail, incoming = {}, {}, {}, {}
    for u in reversed(nodes):
        kids = [v for v in neigh[u] if v > u]
        inside = subtree[u] = {u}.union(*(subtree[v] for v in kids))
        s[u] = orthogonal(
            tuple(x if i in inside else 0 for x, i in zip(row, owner))
            for v in nodes if v not in inside for row in probes[v])
        incoming[u] = orthogonal(
            tuple(x if i not in inside else 0 for x, i in zip(row, owner))
            for v in inside for row in probes[v])
        assert max(len(s[u]), len(incoming[u])) <= int(u != 0)
        m = local[u] + [x for v in kids for x in s[v]]
        assert within(s[u], m)
        detail[u] = orthogonal(perpendicular(x, s[u]) for x in m)
        assert len(detail[u]) + len(s[u]) == len(m)
        for v in nodes:
            if v not in inside:
                assert orthogonal_to(probes[v], detail[u])

    full = [x for u in nodes for x in detail[u]]
    assert len(full) == n*n and len(orthogonal(full)) == n*n
    for i, x in enumerate(full):
        assert orthogonal_to([x], full[:i])

    result = []
    for u in nodes:
        prev = [v for v in nodes if u in subtree[v] and v != u]
        others = [x for v in nodes if v not in prev and v != u for x in detail[v]]
        anc = [x for v in prev for x in detail[v]]
        assert within(s[u], anc)
        # perpendicular gives a nonzero multiple of each nonzero projection.
        jminus = orthogonal(s[u] + [perpendicular(x, others) for x in incoming[u]])
        assert within(jminus, anc)
        j = jminus + detail[u]
        assert len(j) <= len(local[u]) + len(neigh[u])
        assert orthogonal_to(jminus, detail[u])
        rows = [x for v in subtree[u] for x in probes[v]]
        assert within((perpendicular(x, others) for x in rows), j)
        assert within((perpendicular(x, others + detail[u]) for x in rows), jminus)
        result.append((j, jminus, anc + detail[u], anc))
    return result


def verify_projections(n, parent, rng):
    legs = [chart(n, parent, rng) for _ in range(3)]
    triangles = [(n*i+j, n*j+k, n*k+i) for i, j, k in product(range(n), repeat=3)]

    @lru_cache(None)
    def score(x, y, z):
        value = sum(x[i] * y[j] * z[k] for i, j, k in triangles)
        return Fraction(value**2, dot(x, x)*dot(y, y)*dot(z, z))

    def power(a, b, c):
        q = sum(score(*u) for u in product(a, b, c))
        assert q*q <= len(a)*len(b)*len(c)
        return q

    explained, comparable, overlaps = 0, 0, 0
    for node in zip(*legs):
        j, jminus, h, hminus = zip(*node)
        small = power(*j) - power(*jminus)
        big = power(*h) - power(*hminus)
        assert 0 <= small <= big
        explained += small
        comparable += big
        overlaps += power(*jminus)
    assert explained <= comparable <= n**3
    return overlaps > 0 and comparable > explained


def verify_contraction(size, shape, rng):
    adj = {u: set() for u in range(size)}
    for u in range(1, size):
        if shape == 'path':
            v = u-1
        elif shape == 'binary':
            v = (u-1)//2
        else:
            v = rng.choice([v for v in range(u) if len(adj[v]) < 3])
        adj[v].add(u)
        adj[u].add(v)
    d = 5
    weight = [rng.randrange(d+1) for _ in adj]
    total = sum(weight)
    while True:
        edges = [(u, v) for u in adj for v in adj[u] if u < v
                 and len(adj[u]) + len(adj[v]) <= 5 and weight[u]+weight[v] <= 36*d]
        if not edges:
            break
        u, v = rng.choice(edges)
        weight[u] += weight[v]
        adj[u].remove(v)
        for x in adj.pop(v) - {u}:
            adj[x].remove(v)
            adj[x].add(u)
            adj[u].add(x)
    assert sum(weight[u] for u in adj) == total
    assert all(weight[u] <= 36*d and len(adj[u]) <= 3 for u in adj)
    assert len(adj) == 1 or 9*d*len(adj) < total
    return len(adj)


def verify_blocks(p, m):
    n = p*m
    used = [set() for _ in range(3)]
    seen = set()
    for a, c in product(range(p), repeat=2):
        b = (a+c) % p
        for i, j in product(range(m), repeat=2):
            for t in range(m):
                first = (i+((j+t) % m)) % m
                second = (((i+t) % m)+j) % m
                assert first == second
                row, k, col = a*m+i, b*m+first, c*m+j
                if t == 0:
                    for u, e in zip(used, [(row, k), (k, col), (col, row)]):
                        assert e not in u
                        u.add(e)
                assert (row, k, col) not in seen
                seen.add((row, k, col))
    assert all(len(u) == n*n for u in used)
    assert len(seen) == n*n*m
    v = Fraction(7, 5)
    shrink = 1/(1+v)
    risk = n**3 - len(seen) + len(seen)*((1-shrink)**2+v*shrink**2)
    assert 1-risk/n**3 == m*shrink/n


def check_separator():
    rng = Random(140221)
    assert perpendicular((1, 0), [(1, 1)]) == (1, -1)
    assert perpendicular((0, 1), [(1, 1)]) == (-1, 1)
    shapes = [(None, 0, 1, 2, 3, 4), (None, 0, 1, 1, 3, 3, 2)]
    overlap = sum(verify_projections(n, shape, rng)
                  for n in (2, 3, 4) for shape in shapes for _ in range(3))
    assert overlap
    sizes = [verify_contraction(n, shape, rng) for n in (1, 97, 600)
             for shape in ('path', 'binary', 'random') for _ in range(3)]
    assert max(sizes) > 5
    for p, m in product(range(1, 8), repeat=2):
        verify_blocks(p, m)
    places = {4**j+2*4**i for i, j in product(range(80), repeat=2)}
    assert len(places) == 80**2
    print(f"PASS 18 exact projections ({overlap} strict with overlap), "
          f"27 contractions, 49 cyclic schedules, {len(places)} digit locations")


def grid(s, g):
    h, p = s**2, s**3
    graph = {v: set() for v in product(range(p), repeat=3)}
    for v in graph:
        for axis in range(3):
            x = v[axis]
            if x == p-1 or ((x+1) % h == 0 and v[(axis+1) % 3] % g):
                continue
            w = tuple(a + (b == axis) for b, a in enumerate(v))
            graph[v].add(w)
            graph[w].add(v)
    return graph


def check_order(graph, s, g):
    p, h = s**3, s**2

    def key(v):
        return tuple(x // h for x in v), tuple(x % h for x in v)

    cut, width = 0, 0
    seen = set()
    for v in sorted(graph, key=key):
        cut += len(graph[v]) - 2*len(graph[v] & seen)
        seen.add(v)
        width = max(width, cut)
    assert cut == 0 and width <= 3*(p*p//g+h*h)
    return width


def star_tree(steps):
    edges = [(0, 1)]
    size = 2
    for _ in range(steps):
        updated = []
        for x, y in edges:
            updated.extend((size, z) for z in [x, y, *range(size+1, size+7)])
            size += 7
        edges = updated
    graph = {i: set() for i in range(size)}
    for x, y in edges:
        graph[x].add(y)
        graph[y].add(x)
    assert size == 8**steps + 1
    return graph


def check_balls(graph, tree):
    assert max(map(len, graph.values())) <= (8 if tree else 6)
    diameter = 0
    for root in graph:
        q = deque([root])
        dist = {root: 0}
        while q:
            v = q.popleft()
            for w in graph[v]:
                if w not in dist:
                    dist[w] = dist[v]+1
                    q.append(w)
        assert len(dist) == len(graph)
        eccentricity = max(dist.values())
        diameter = max(diameter, eccentricity)
        shells = Counter(dist.values())
        volume = 1
        for r in range(1, eccentricity+1):
            volume += shells[r]
            if tree:
                assert r**3 <= 8*volume and volume <= 15*((2*r)**3+1)
            else:
                assert (r//24+1)**3 <= volume <= (2*r+1)**3
    return diameter


def verify_line(s, g, gather):
    """One trunk and its teeth. Gather and fan-out under the actual depth clocks."""
    p, h = s**3, s**2
    length = p+g
    coords = list(product(range(p), range(g)))
    parent = {(x, r): (x, r-1) if r else (x-1, r)
              for x, r in coords if (x, r) != (0, 0)}
    children = {v: [] for v in coords}
    for v, w in parent.items():
        children[w].append(v)
    received, stored = {}, {}
    for tick in range(2*length+h*g+1):
        sent = {}

        def forward(u, w, value):
            assert (u, w) not in sent
            assert sum(abs(i-j) for i, j in zip(u, w)) == 1
            sent[u, w] = value

        for v in coords:
            x, r = v
            depth = x+r
            m = tick+depth-length
            if 0 <= m < h*g:
                match = (x % h)*g+r == m
                supply = match and (gather or x < h)
                value = (1 << x//h) if supply else 0
                for w in children[v]:
                    incoming, packet = received.pop((w, v))
                    assert incoming == m and packet & value == 0
                    value |= packet
                if depth:
                    forward(v, parent[v], (m, value))
            m = tick-depth-length
            if 0 <= m < h*g:
                if depth:
                    incoming, value = received.pop((parent[v], v))
                    assert incoming == m
                if (x % h)*g+r == m and (not gather or x < h):
                    assert v not in stored
                    stored[v] = value
                for w in children[v]:
                    forward(v, w, (m, value))
        assert not received
        received = sent
    assert not received
    assert len(stored) == (h if gather else p)*g
    assert set(stored.values()) == ({(1 << s)-1} if gather else {1})


def addresses(s, v):
    h = s**2
    i, k, j = v
    a, b = divmod(j % h, s)
    x = (s*i+a, s*k+b)
    b, c = divmod(i % h, s)
    y = (s*k+b, s*j+c)
    c, a = divmod(k % h, s)
    z = (s*j+c, s*i+a)
    return x, y, z


def verify_schedule(s):
    """Verify all layouts, all elementary triples, and the two output sums."""
    n, p, h = s**4, s**3, s**2
    rng = Random(9531+s)
    matrices = [[[rng.randrange(-3, 4) for _ in range(n)]
                 for _ in range(n)] for _ in range(3)]
    slots = [Counter() for _ in range(3)]
    xy, trace = Counter(), 0
    seen = bytearray(n**3)
    for v in product(range(p), repeat=3):
        i, k, j = v
        for f, (edge, axis) in enumerate(zip(addresses(s, v), (2, 0, 1))):
            if v[axis] < h:
                slots[f][edge] += 1
        for a, b, c in product(range(s), repeat=3):
            t = (a*s+b)*s+c
            time = h-1+sum(u % h for u in v)+t
            xslot = (i, k, j//h*h+a*s+b)
            yslot = (i//h*h+b*s+c, k, j)
            zslot = (i, k//h*h+c*s+a, j)
            for w, axis in zip((xslot, yslot, zslot), (2, 0, 1)):
                d = sum(u % h for u in v) - v[axis] % h
                assert time == d+t+h-1-w[axis] % h+w[axis] % h+v[axis] % h
            row, inner = addresses(s, xslot)[0]
            middle, col = addresses(s, yslot)[1]
            assert inner == middle and addresses(s, zslot)[2] == (col, row)
            idx = n*n*row+n*inner+col
            assert not seen[idx]
            seen[idx] = 1
            value = matrices[0][row][inner]*matrices[1][inner][col]
            xy[row, col] += value
            trace += value*matrices[2][col][row]
    assert all(seen)
    for copies in slots:
        assert len(copies) == n*n and set(copies.values()) == {1}
    check = 0
    x, y, z = matrices
    for i, j in product(range(n), repeat=2):
        want = sum(x[i][k]*y[k][j] for k in range(n))
        assert xy[i, j] == want
        check += want*z[j][i]
    assert check == trace
    v, rho = Fraction(7, 5), 3
    lam = rho/(rho+v)
    assert (1-lam)**2 + lam**2*v/rho == v/(rho+v)


def main():
    for s in (2, 3):
        verify_schedule(s)
        for g in (1, s, s*s):
            graph = grid(s, g)
            width = check_order(graph, s, g)
            if s == 2:
                assert check_balls(graph, False) == 3*(s**3-1)
            for gather in (True, False):
                verify_line(s, g, gather)
            print(f"PASS s={s} g={g} grid={len(graph)} max prefix edges={width}")
    for level in (0, 1, 2, 3):
        assert check_balls(star_tree(level), True) == 2**level
    print("PASS all rooted balls at s=2 and tree levels 0 through 3")


if __name__ == "__main__":
    check_separator()
    main()
