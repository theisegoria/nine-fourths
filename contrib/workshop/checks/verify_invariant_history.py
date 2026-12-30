# SPDX-License-Identifier: Apache-2.0
"""Exact finite checks for INVARIANT_HISTORY.md. Run with Python 3.10+."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product


def add(k, l):
    return (k[0] + l[0], k[1] + l[1], k[2] + l[2])


def neg(k):
    return tuple(-x for x in k)


def dot(k, l):
    return sum(x*y for x, y in zip(k, l))


def size(k):
    return max(map(abs, k))


def verify(N, m):
    assert N >= m >= 3 and N % 2 and m % 2 and m % 5
    K, D = 1000*N, N*m*m
    B, ys = K + 340*m, 380*m
    x = [5*(121*N+2+2*i) for i in range(N)]
    a = [10*(19*m+1+2*t) for t in range(m)]
    y = [20*(19*m+1+d) for d in range(2*m-1)]
    c = [min(d+1, 2*m-1-d) for d in range(2*m-1)]
    assert Counter(v+w for v in a for w in a) == dict(zip(y, c))

    waves = {}
    # Sparse real velocities with raw directional factors. For H, strip
    # R/m from A,C and R/sqrt(Nm) from B,D before taking cross terms.
    def put(k, tag, axis, amplitude=1, phase=0):
        assert k not in waves and neg(k) not in waves and size(k)
        assert axis is None or (4*k[1]+3*k[2] == 0 if axis == 3 else k[axis] == 0)
        for l, exponent in ((k, phase), (neg(k), -phase)):
            waves[l] = (tag, axis, F(amplitude), exponent)

    dyad = [1 << j for j in range(m.bit_length())]
    for t in dyad:
        put((0, 36*t, -48*t), "X", 0)
        put((40*t, 12*t, -16*t), "X", 3)
        put((40*t, 48*t, -64*t), "X", 3, F(1, 4), -1)
    put((0, 51*m, -68*m), "E", 3)
    inv20 = pow(20, -1, m)
    inv51m = pow(51*m, -1, 4)
    cap = 20*m*(K//(20*m))
    labels = set()
    for i, j, l in product(range(N), range(m), range(m)):
        k = (700*N+10*i, cap-20*j, cap-20*l)
        put(k, "P", None)
        assert F(k[0], 5*N) % 1 == F(2*i % N, N)
        assert F(-k[1]*inv20, m) % 1 == F(j, m)
        assert F(-k[2]*inv20, m) % 1 == F(l, m)
        labels.add((2*i % N, j, l))
    assert len(labels) == D
    for u, v in zip(y, c):
        for z in a:
            put((0, -u, B-z), "A", 0, F(v*ys, m*u))
            put((0, B-z, -u), "C", 0, -F(v*ys, m*u))
    for u, v in product(x, a):
        put((u, 0, -B-v), "B", 1)
        put((u, -B-v, 0), "D", 2)

    for k, (tag, axis, amp, phase) in waves.items():
        # The phase translations on every individual mode, independent
        # of the site and of all derivative and time labels.
        assert k[0] % 2 == (tag in "BD")
        assert (k[1]*inv51m) % 4 == ((1 if k[1] > 0 else 3) if tag == "E" else 0)
        if tag == "E":
            assert k[0] == 0 and k[1] % m == k[2] % m == 0
        if tag in "ABCD":
            assert K+130*m < size(k) < K+550*m
        else:
            assert size(k) <= K

    # Every ordered signed pair. No restrictions on the initially
    # invisible frequencies when testing modal real work and triads.
    raw = defaultdict(lambda: [F(0)]*3)
    work = Counter()
    for k, (p, i, alpha, f) in waves.items():
        for l, (q, j, beta, g) in waves.items():
            z = add(k, l)
            if z in waves:
                t, w, gamma, h = waves[z]
                if p == q == t == "X":
                    if i == 0 and l[i] and j == w:
                        ell = abs(k[2]) // 48
                        assert abs(l[0]) == abs(z[0]) == 40*ell
                        real_part = (1, 0, -1, 0)[(1+f+g-h) % 4]
                        work[z] += l[i]*alpha*beta*gamma*real_part/(20*ell)
                else:
                    assert i == j == w == 0 and p+q+t != "XXX"
            if size(z) > K:
                continue
            assert (p in "ABCD") == (q in "ABCD")
            if p == "E" or q == "E":
                assert "P" not in (p, q)
                assert (4*l[1]+3*l[2] if i == 3 else l[i]) == 0
            if p in "ABCD" and l[i]:
                assert p+q in ("AB", "BA", "CD", "DC")
                raw[z][j] += alpha*beta*l[i]

    # Works and exact plateau boundaries with both Fourier signs.
    expected_work = {}
    radii, cubes = Counter(), Counter()
    for ell in dyad:
        for height, sign in ((4, 1), (16, -1)):
            k = (40*ell, 3*height*ell, -4*height*ell)
            expected_work[k] = expected_work[neg(k)] = F(sign, 2)
    assert dict(work) == expected_work
    for k, weight in work.items():
        radii[dot(k, k)] += weight
        cubes[size(k)] += weight
    assert {k:v for k,v in radii.items() if v} == {2000:1, 8000*dyad[-1]**2:-1}
    assert {k:v for k,v in cubes.items() if v} == {r:sgn for t in dyad for r,sgn in ((40*t,1),(64*t,-1))}

    # Check the unprojected convective vector at both signs before
    # restoring the product R^2/(m sqrt(Nm)) and common translation.
    weights = Counter()
    assert len(raw) == 2*N*len(y)**2
    for i, d, e in product(range(N), range(len(y)), range(len(y))):
        k = (x[i], -y[d], -y[e])
        assert k[0] % 2 and k[1] % 2 == k[2] % 2 == 0
        h = F(x[i]*ys*c[d]*c[e], m)
        assert raw[k] == [0, h/y[d], -h/y[e]]
        assert raw[neg(k)] == [-t for t in raw[k]]
        assert dot(k, raw[k]) == 0
        # Translation exponent as a rational character in each slot.
        r = ((2*i+2) % N, (d+1) % m, (e+1) % m)
        for num, den, residue, period in zip((k[0],-inv20*k[1],-inv20*k[2]), (5*N, m, m), r, (N,m,m)):
            assert (F(num, den)-F(residue, period)) % 1 == 0
        weights[r] += 2*dot(raw[k], raw[k])/(N*m**3)  # R^4 omitted
    assert len(weights) == D
    assert max(weights.values()) == weights[0,0,0]
    unit = F(605*380, 420)**2 * N / m
    ratio = 4*F(615,605)**2*F(420,380)**2
    assert min(weights.values()) >= unit
    assert max(weights.values()) <= unit*ratio
    assert sum(weights.values()) <= ratio*F(19,27)**2*D*unit
    assert ratio*F(19,27)**2 < F(251,100)
    assert F(8,5)**4*F(605*380,420)**2 > 1_900_000
    eig = sorted(((w+weights[tuple(-a % b for a,b in zip(r,(N,m,m)))])/2
                  for r,w in weights.items()), reverse=True)
    assert eig[0] == weights[0,0,0] and sum(eig) == sum(weights.values())
    skip = D-97*D//100
    assert sum(eig[-skip:])*100 > sum(eig)+F(22,100)*D*unit
    print(f"N={N} m={m} signed_pairs={len(waves)**2} "
          f"active_modes={len(raw)} rank={len(eig)} leading_DC=yes")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled.")
    for args in ((3,3), (7,3), (5,3), (7,7), (11,7)):
        verify(*args)
