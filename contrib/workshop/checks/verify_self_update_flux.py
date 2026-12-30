# SPDX-License-Identifier: MIT
"""Exact checks for one self-update, its energy flux and invisible inputs.

The phases lie in Z[w,i], w^2+w+1=0 and i^2=-1. Every wave is an
integer vector times one Eisenstein integer times i^e. Both signs of
each wave are included. All square roots in the three-by-three-by-three
transform normalization are removed on both sides of the identities.
"""
from collections import defaultdict
from itertools import product
from math import lcm
from random import Random


if not __debug__:
    raise SystemExit("Run without -O to enable the checks.")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def times(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, x*v+y*u-y*v


def conjugate(a):
    return a[0]-a[1], -a[1]


def twice_real(a, e):
    """Coefficients of 1 and sqrt(3) in 2 Re(i^e (a0 + a1 w))."""
    x, y = a
    return ((2*x-y, 0), (0, -y), (y-2*x, 0), (0, y))[e % 4]


def phase(r):
    return ((1, 0), (0, 1), (-1, -1))[r % 3]


SITES = list(product(range(3), repeat=3))
BAND = list(product(range(-1, 2), repeat=3))


def transform(a):
    """Unscaled DFT with the negative exponent."""
    result = {}
    for k in SITES:
        z = [0, 0]
        for s, val in zip(SITES, a):
            x, y = phase(-dot(s, k))
            z[0] += val*x
            z[1] += val*y
        result[k] = tuple(z)
    return result


def put(field, k, vector, u=(1, 0), e=0):
    assert dot(vector, k) == 0 and k != (0, 0, 0)
    assert k not in field and neg(k) not in field
    field[k] = vector, u, e
    field[neg(k)] = vector, conjugate(u), -e


def rhs_work(field):
    """Pair each ordered raw advective term with the transverse output.

    Pressure drops out since k·test(k)=0. Return twice the real work.
    """
    work = defaultdict(lambda: [0, 0])
    for p, (u, x, e) in field.items():
        assert dot(p, u) == 0
        for q, (v, y, f) in field.items():
            k = add(p, q)
            if k not in field:
                continue
            w, z, g = field[k]
            c = dot(u, q) * dot(v, w)
            if c:
                a, b = twice_real(times(times(x, y), conjugate(z)), e+f-g+1)
                work[k][0] += c*a
                work[k][1] += c*b
    assert all(sum(v[i] for v in work.values()) == 0 for i in (0, 1))
    return work


def low_flux(work, b2):
    return tuple(-sum(z[j] for k, z in work.items() if dot(k, k) <= b2)
                 for j in (0, 1))


def output():
    return product(range(-5, 6), range(-2, 3), range(31, 36))


def packets(a, b, dilation):
    """m=3. Use common integer polarization scales within each bank."""
    assert dilation in (1, 5)
    uhat, vhat = transform(a), transform(b)
    s = 0 if dilation == 1 else 3
    d = dilation
    f = {}
    lu = lcm(8*d, 9*d, 10*d)
    lv = 2*lcm(23*d, 24*d, 25*d)
    for p in BAND:
        r = tuple(x % 3 for x in p)
        k = p[0]*d, p[1]*d+s, (p[2]+9)*d
        put(f, k, (lu, 0, -(lu//k[2])*k[0]), uhat[r])
        for t, g in ((-1, -lv//2), (0, lv), (1, -lv//2)):
            k = (p[0]+3*t)*d, p[1]*d+s, (p[2]+24)*d
            put(f, k, (0, g, -(g//k[2])*k[1]), vhat[r])
    assert len(f) == 8*27
    if d == 1:
        assert all(dot(k, k) < 27**2 for k in f)
    return f, lu*lv


def receiver(c, offset):
    f = {}
    chat = transform(c)
    for k in output():
        assert dot(k, k) > 30**2
        put(f, k, (k[1], -k[0], 0), chat[tuple(x % 3 for x in k)], 1+offset)
    return f


def decode(field, d):
    """Return unscaled curl samples. No mask identity used here."""
    out = {tuple(d*x + (6 if d == 5 and j == 1 else 0)
                 for j, x in enumerate(k)): k for k in output()}
    modes = defaultdict(lambda: [0, 0])
    for p, (u, x, e) in field.items():
        for q, (v, y, f) in field.items():
            k = add(p, q)
            if k in out:
                assert e == f == 0
                c = -dot(u, q) * (k[0]*v[1] - k[1]*v[0])
                a, b = times(x, y)
                modes[out[k]][0] += c*a
                modes[out[k]][1] += c*b
    result = []
    for s in SITES:
        z = [0, 0]
        for k, v in modes.items():
            a, b = times(phase(dot(k, s)), v)
            z[0] += a
            z[1] += b
        assert z[1] == 0
        result.append(z[0])
    return result


def carriers():
    """All horizontal mask terms at a range of odd sizes."""
    count = 0
    for m in (1, 3, 5, 7, 9, 11, 35):
        h = (m-1)//2
        limits = sorted({-h, 0, h})
        for d in (1, 5):
            s = 0 if d == 1 else m
            for p, q in product(product(limits, repeat=3), repeat=2):
                x = p[0]*d, p[1]*d+s, (p[2]+3*m)*d
                y = q[0]*d, q[1]*d+s, (q[2]+8*m)*d
                u, v = (x[2], 0, -x[0]), (0, y[2], -y[1])
                assert dot(x, u) == dot(y, v) == 0
                trial = 0
                for shift, weight in ((0, 2), (m, -1), (-m, -1)):
                    w = add(y, (d*shift, 0, 0))
                    k = add(x, w)
                    assert max(map(abs, k)) <= d*12*m
                    assert dot(w, v) == 0
                    raw = tuple(dot(u, w)*t + dot(v, x)*z for z, t in zip(u, v))
                    curl = k[1]*raw[0] - k[0]*raw[1]
                    projected = tuple(dot(k, k)*a-dot(k, raw)*b for a, b in zip(raw, k))
                    assert k[1]*projected[0]-k[0]*projected[1] == dot(k, k)*curl
                    trial += weight*curl
                assert trial == 2*(m*d)**2*x[2]*y[2]
                count += 1
    return count


def shears(signs, phases=None):
    """Comparable dyadic amplitudes with unit absolute flux, cleared denominators."""
    f = {}
    scale = 2**(len(signs)+1)
    for j, sign in enumerate(signs):
        l = 2**j
        a = scale // (2**(j//3))
        c = sign*(scale*2**(2*(j//3)))//(4*l)
        assert 4*l*a*a*c == sign*scale**3
        assert l*a**3 >= scale**3 and l*a**3 < 8*scale**3
        x, y = phases[j] if phases else (0, 0)
        put(f, (0, 0, 3*l), (a, 0, 0), phase(x))
        put(f, (2*l, 0, l), (0, a, 0), phase(y))
        put(f, (2*l, 0, 4*l), (0, c, 0), phase(x+y), 1)
    return f, scale


def profile():
    """All sign patterns through six octaves. Check each jump of the flux."""
    for signs in product((-1, 1), repeat=6):
        f, scale = shears(signs)
        assert len(f) == 36
        work = rhs_work(f)
        for j, sign in enumerate(signs):
            for b2 in (5*4**j, 9*4**j, 20*4**j-1):
                assert low_flux(work, b2) == (2*sign*scale**3, 0)
        assert low_flux(work, 4) == low_flux(work, 20*4**5) == (0, 0)
    return 64


def powers(field):
    result = {}
    for k, (v, a, _) in field.items():
        u, z = times(a, conjugate(a))
        assert z == 0
        result[k] = u*dot(v, v)
    return result


def indistinguishable():
    """108 sign probes and 108 fixed-bank, varying-shear controls."""
    sparse, _ = shears([1]*6)
    reference = rhs_work(sparse)
    ones = [1]+[0]*26
    fixed, _ = packets(ones, ones, 5)
    reference_powers = powers(fixed | sparse)
    # Both families use the same unnormalized bank in this finite test.
    for j, (s, x, y) in enumerate(product(range(27), (-1, 1), (-1, 1))):
        a = [x*int(z == s) for z in range(27)]
        b = [y*int(z == s) for z in range(27)]
        h, g = packets(a, b, 5)
        assert powers(h | sparse) == reference_powers
        assert rhs_work(h | sparse) == reference
        target = [x*y*g*25*3**2*27**2*int(z == s) for z in range(27)]
        assert decode(h | sparse, 5) == target
        control, _ = shears([1]*6, [(j//3**i % 3, (2*j+i)%3) for i in range(6)])
        assert powers(fixed | control) == reference_powers
        assert rhs_work(fixed | control) == reference
    return j+1


def main():
    cnt = carriers()
    profiles = profile()
    rand = Random(41)
    a, b, c = ([rand.randint(-4, 4) for _ in SITES] for _ in range(3))
    ab = [x*y for x, y in zip(a, b)]
    abc = dot(ab, c)
    assert abc != 0
    bank, gain = packets(a, b, 1)
    assert not rhs_work(bank)
    assert decode(bank, 1) == [gain*3**2*27**2*x for x in ab]
    for offset, sign in enumerate((1, 0, -1, 0)):
        work = rhs_work(bank | receiver(c, offset))
        assert low_flux(work, 27**2) == (4*sign*gain*3**2*27**2*abc, 0)
    sparse, _ = shears([1]*6)
    for sign in (1, -1):
        hidden, gain = packets([sign*x for x in a], b, 5)
        u = sparse | hidden
        assert len(u) == len(hidden) + len(sparse)
        assert max(max(map(abs, k)) for k in u) <= 6*32
        assert rhs_work(u) == rhs_work(sparse)
        assert decode(u, 5) == [sign*25*gain*3**2*27**2*x for x in ab]
    probes = indistinguishable()
    print(f"OK: {cnt} mask identities, {profiles} shear spectra, 27 real products,")
    print(f"4 flux phases, {probes} signed site probes and {probes} controls.")


if __name__ == "__main__":
    main()
