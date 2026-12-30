# SPDX-License-Identifier: MIT
"""Exact sparse Fourier checks for FOUR_FIFTHS_RECORD.md.

Represent each complex vector by two integer entries (k, phase), where
phase is 0 for real and 1 for imaginary. Clear one common denominator for
the single-orbit examples. For the mirror packet remove its real scaling
per pair of copied modes, then restore the squared scaling for (3).
No cutoff-sized grids or floating-point arithmetic are used.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, factorial, isqrt, prod
from sys import argv


if not __debug__:
    raise SystemExit("Run without -O to enable the checks.")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def scale(c, a):
    return tuple(c*x for x in a)


def signs(m):
    f = g = (1,)
    while len(f) < m:
        f, g = f+g, f+scale(-1, g)
    assert len(f) == m
    for shift in range(1, m):
        assert dot(f[shift:], f[:-shift])+dot(g[shift:], g[:-shift]) == 0
    return f


ZERO = (0, 0, 0)


def wave(u, k, real=ZERO, imag=ZERO):
    assert dot(k, real) == dot(k, imag) == 0
    for phase, v in enumerate((real, imag)):
        if any(v):
            assert (k, phase) not in u and (scale(-1, k), phase) not in u
            u[k, phase] = v
            u[scale(-1, k), phase] = scale((-1)**phase, v)


def background(j, denominator):
    u = {}
    for t in range(j+1):
        l = 8**t
        r = denominator // 2**t
        assert r % 16 == 0
        wave(u, (0, 0, 63*l), (0, r, 0))
        wave(u, (0, 8*l, l), (r, 0, 0))
        wave(u, (0, 8*l, 64*l), imag=(-r//16, 0, 0))
    return u


def mirror(u):
    return {(k, s): scale((-1)**(s+1), v) for (k, s), v in u.items()}


def support(u):
    return {k for k, s in u}


def band(u, m, low=17, high=34):
    return {(k, s): v for (k, s), v in u.items()
            if (low*m)**2 <= dot(k, k) <= (high*m)**2}


def response(u, cutoff):
    # Raw advection before pressure projection. Also expand the cube
    # of the longitudinal increment independently in angular monomials.
    out = defaultdict(lambda: [0, 0, 0])
    triads = Counter()
    live = support(u)
    for (p, s), v in u.items():
        for (q, t), w in u.items():
            k = p[0]+q[0], p[1]+q[1], p[2]+q[2]
            phase = s+t+1
            c = (v[0]*q[0]+v[1]*q[1]+v[2]*q[2]) * (-1)**(phase//2)
            if c and max(map(abs, k)) <= cutoff:
                row = out[k, phase % 2]
                for i in range(3):
                    row[i] += c*w[i]
            if k in live:
                a = phase % 2
                z = u.get((k, a), ZERO)
                ph = s+t-a
                for i, x in enumerate(v):
                    for j, y in enumerate(w):
                        for l, zz in enumerate(z):
                            if x*y*zz:
                                axes = tuple((i, j, l).count(r) for r in range(3))
                                triads[k, axes] += (1 if ph % 4 == 1 else -1)*x*y*zz
    return {k: tuple(v) for k, v in out.items() if any(v)}, triads


def work(u, out):
    result = Counter()
    for (k, s), v in u.items():
        result[k] += dot(v, out.get((k, s), ZERO))
    return result


def powers(data, project=False):
    # Squared complex length after optional orthogonal Leray projection.
    result = Counter()
    for (k, _), v in data.items():
        result[k] += dot(v, v)
        if project:
            result[k] -= Fraction(dot(v, k)**2, dot(k, k))
        assert result[k] >= 0
    return result


@cache
def sphere_moment(exponents):
    if any(d % 2 for d in exponents):
        return Fraction(0)
    return Fraction(prod(prod(range(1, d, 2)) for d in exponents),
                    prod(range(1, sum(exponents)+2, 2)))


def check_longitudinal(triads, weights):
    # Evaluate the Taylor coefficients directly by sphere moments.
    for d in range(1, 12, 2):
        lhs = 0
        for (k, axes), value in triads.items():
            if not value:
                continue
            for a in range(d+1):
                for b in range(d-a+1):
                    c = d-a-b
                    monomial = k[0]**a*k[1]**b*k[2]**c
                    lhs += (value*monomial*comb(d, a)*comb(d-a, b)
                            * sphere_moment(add(axes, (a,b,c))))
        lhs *= Fraction(6*(-1)**(d//2), factorial(d))
        rhs = sum(w*dot(k,k)**(d//2) for k, w in weights.items())
        rhs *= Fraction(-12*(-1)**(d//2), factorial(d)*(d+2)*(d+4))
        assert lhs == rhs, (d, lhs, rhs)


def increment_laws(pair, m):
    # Full and octave increments jointly. On a 3^3 torus the samples
    # are in Q(sqrt(3)). Store twice the two coefficients separately.
    grid = list(product(range(3), repeat=3))

    def sample(data, x):
        val = [ZERO, ZERO]
        for (k, s), a in data.items():
            mult = ((2, -1, -1), (0, -1, 1))[s][dot(k, x) % 3]
            val[s] = add(val[s], scale(mult, a))
        return val[0]+val[1]

    fields = []
    for data in pair:
        octave = band(data, m)
        fields.append({x: sample(data, x)+sample(octave, x) for x in grid})
    for t in grid:
        def histogram(f):
            return Counter(add(f[tuple(v % 3 for v in add(x, t))],
                               scale(-1, f[x])) for x in grid)
        assert histogram(fields[0]) == histogram(fields[1])


def common(pair, j, denominator):
    m = 8**j
    x = background(j, denominator)
    expected = work(x, response(x, 64*m)[0])
    assert not band(x, m)
    assert powers(pair[0]) == powers(pair[1])
    increment_laws(pair, m)
    for u in pair:
        assert all(k != ZERO and max(map(abs, k)) <= 64*m for k in support(u))
        assert u in (x | band(u, m), mirror(x) | band(u, m))
        out, triads = response(u, 64*m)
        weights = work(u, out)
        assert {k: v for k, v in weights.items() if v} == {
            k: v for k, v in expected.items() if v}
        radial = Counter()
        for k, w in weights.items():
            radial[dot(k,k)] += w
        assert {n: w for n, w in radial.items() if w} == {
            65: denominator**3, 65*64*m*m: -denominator**3}
        check_longitudinal(triads, weights)
        octave = band(u, m)
        y = band(response(octave, 64*m)[0], m)
        assert not any(work(octave, y).values())
        yield out, y


def ergodic(j, h):
    m = 8**j
    assert h <= m//600 and isqrt(h)**2 == h
    # epsilon = 1/4, delta^2 = 21/25, B = 1/400, A = 10000.
    denominator = 16*20*m*400*h*2**j
    r = denominator // 2**j
    f, g, p = {}, {}, {}
    wave(f, (0, 30*m, 0), (0, 0, r))
    for sign in (-1, 1):
        wave(f, (0, sign*15*m, 25*m), (r, 0, 0))
    s = signs(h)
    for a in range(h):
        v = r*10000*s[a]//isqrt(h)
        wave(g, (20*m+5*a, 0, 0), (0, v, 0), (0, 0, v))
    for b, c in product(range(h), repeat=2):
        y, z = 20*m+5*b, 5*c
        v = r*s[b]*s[c]//(400*h*20*m)
        wave(p, (0, y, z), (20*m*v, 0, 0), (0, z*v, -y*v))

    other = background(j, denominator) | f | p
    assert all(k[0] == 0 for k in support(other))
    pair = other | g, other | mirror(g)
    missing = {add(a, b) for a in support(g) for b in support(p)}
    assert len(missing) == 4*h**3 and missing.isdisjoint(support(pair[0]))
    unit = (m*r*r)**2
    for sign, (out, y) in zip((1, -1), common(pair, j, denominator), strict=True):
        assert powers(out, True)[20*m, 30*m, 0] > 0
        yp = powers(y, True)
        yf = sum(yp[k] for k in support(f))
        assert yf == 2500*unit
        assert not any(yp[k] for k in support(pair[0])-support(f))
        cross = [yp[k] for k in missing]
        err = sum(yp.values())-yf-sum(cross)
        assert 0 <= err <= Fraction(25, 4)*unit
        factor = Fraction(25**2*unit, h**3)
        if sign == 1:
            assert max(cross) <= factor*Fraction(60*h, m)**2
            assert 16*(err+sum(cross)) <= sum(yp.values())
        else:
            assert min(cross) >= 38**2*factor
            assert max(cross) <= 42**2*factor
            required = (sum(cross)-Fraction(21, 25)*sum(yp.values()))/max(cross)
            assert required >= Fraction(4, 25)*h**3
        print(f"single orbit m={m} h={h} sign={sign:+d} mixed slots={len(missing)}")


def mixture(j, h):
    m = 8**j
    assert h <= m//32
    c = 5*((9*m+2)//5)
    denominator = 16*2**j
    amplitude = 128
    g, p = {}, {}
    wave(g, (2*c, 0, 0), (0, amplitude, 0))
    s = signs(h)
    for sign, a, b, d in product((-1, 1), range(h), range(h), range(h)):
        x, y, z = sign*c+5*a, 2*c+5*b, 2*c+5*d
        wave(p, (x,y,z), scale(s[a]*s[b]*s[d], (0, -z, y)))
    u = background(j, denominator) | g | p
    pair = u, mirror(u)
    (raw, y), (raw_mirror, y_mirror) = common(pair, j, denominator)
    assert raw_mirror == mirror(raw) and y_mirror == y
    z = {(k, 1): scale(amplitude*k[1], v) for (k, _), v in p.items()}
    assert band(y, m, 26, 28) == z
    assert not (support(g) & support(y))
    assert powers(raw, True)[3*c, 2*c, 2*c] > 0
    assert all(dot(k, v) == 0 for (k, _), v in z.items())
    # Check that restoring scalar weights cannot introduce extra paths.
    for k in support(p):
        origins = [add(k, a) for a in support(g) if add(k, a) in support(p)]
        assert len(origins) == 1 and origins[0][1:] == k[1:]
        assert p[origins[0], 0] == p[k, 0]
    assert len(z) == 4*h**3
    # Restore the squared packet normalization of (3), with rho = 2^-j.
    # The convolution is bilinear and each retained packet output receives
    # exactly one nonzero summand, from the other copy of the same weight.
    normalized = []
    for k, length in powers(z, True).items():
        q = Fraction((18*m)**2, 2**(2*j)*4*h**3*k[1]**2*(k[1]**2+k[2]**2))
        normalized.append(q*length)
    a = 2*amplitude*2**j
    total = (9*a*2**j)**2
    assert set(normalized) == {Fraction(total, 4*h**3)}
    for d in range(4*h**3+2):
        assert sum(normalized[d:])/total == max(0, 1-Fraction(d, 4*h**3))
    print(f"mirror m={m} h={h} equal eigenvalues={len(z)}")


if __name__ == "__main__":
    ergodic(4, 4)
    if "--large" in argv:
        ergodic(5, 16)
    mixture(2, 2)
    mixture(3, 4)
    print("PASS joint increments, modal powers and work, six angular Taylor "
          "coefficients, octave bounds, mirror spectrum and missing modes")
