# SPDX-License-Identifier: MIT
"""Reset schedules, noise moments and exponents in PERSISTENT_GAIN.md."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod

from verify_calibrated_mesh import STRASSEN

if not __debug__:
    raise SystemExit("Run without -O so that assertions execute.")


def keep(g, r, offset):
    if offset//g == (offset+r-1)//g:
        return 0
    assert (offset+r)//g == (offset+2*r-1)//g
    return r


def resets():
    count = 0
    for g in range(2, 52):
        for r, phase in product(range(1, g//2+1), range(g)):
            i = keep(g, r, phase)
            j = keep(g, r, phase+2*g)
            assert i == j
            assert len({(phase+i+x)//g for x in range(r)}) == 1
            assert (phase+i+r-1)//g < (phase+2*g+j)//g
            count += 1
    assert keep(1, 1, 2) == 0
    # Too short a lifetime really can cut both copies.
    assert all((1+o)//3 != (1+o+3)//3 for o in (0, 4))
    return count


def sumsq(xs):
    return sum(x*x for x in xs)


def strassen():
    total = defaultdict(int)
    fresh = 0
    for t, (a, b, c) in enumerate(STRASSEN):
        if t == 0:
            c = (1, F(1, 4), 0, 1)
        fresh += prod(map(sumsq, (a, b, c)))
        for x, y, z in product(range(4), repeat=3):
            total[x, y, z] += a[x]*b[y]*c[z]
    bias = dict(total)
    for i, k, j in product(range(2), repeat=3):
        bias[2*i+k, 2*k+j, 2*i+j] -= 1
    assert sumsq(bias.values()) == F(1, 4)
    assert (sumsq(total.values()), fresh) == (F(33, 4), F(129, 4))


def schedule():
    # p coarse blocks, l fine blocks per axis, h offsets, serial repeats.
    # Test a nonuniform phase along each reduction line. Every physical
    # event carries a gain chosen by site and absolute skewed time.
    p, l, h, repeats, b, n, g = 2, 2, 2, 2, 2, 7, 17
    r = len(STRASSEN)
    width = p*h
    assert n < p*l*b and b*b <= width

    def entry(x, y, salt):
        return ((5*x+2*y+salt) % 11-5) if max(x, y) < n else 0

    def gain(i, k, j, job):
        shift = width-1+i+k+j+2*g*job+(i*7+k*3+j*2) % g
        good = keep(g, r, shift)
        batch = (shift+good)//g
        assert batch == (shift+good+r-1)//g
        return good, (i+3*k+5*j+batch) % 13-6

    def index(site, fine, pos, rep):
        return (site//h*l+fine)*b+(pos+site % h+rep) % b

    def encode(left, right, u, v, rep, salt, a):
        return sum(c*entry(index(left, u, t//b, rep), index(right, v, t % b, rep), salt)
                   for t, c in enumerate(a))

    # Reduce over k before decoding. Check independently against the
    # actual entrywise answer with gains *inside* the inner-index sum.
    actual, direct = defaultdict(int), defaultdict(int)
    for job, (u, v, w, rep) in enumerate(product(range(l), range(l), range(l), range(repeats))):
        for i, j in product(range(width), repeat=2):
            start = 2*(width-1)+i+j+2*g*job
            for a0, (a, b0, c) in enumerate(STRASSEN):
                for copy in (0, r):
                    value = 0
                    for k in range(width):
                        good, mult = gain(i, k, j, job)
                        arrival = width-1+i+k+j+2*g*job+copy+a0
                        assert arrival+width-1-k == start+copy+a0
                        if copy == good:
                            value += (mult*encode(i, k, u, v, rep, 1, a)
                                      * encode(k, j, v, w, rep, 3, b0))
                    for t, coef in enumerate(c):
                        x, y = index(i, u, t//b, rep), index(j, w, t % b, rep)
                        actual[x, y] += value*coef
            for k in range(width):
                mult = gain(i, k, j, job)[1]
                for e, f, d in product(range(b), repeat=3):
                    x = index(i, u, e, rep)
                    z = index(k, v, f, rep)
                    y = index(j, w, d, rep)
                    direct[x, y] += mult*entry(x, z, 1)*entry(z, y, 3)
    assert actual == direct and sumsq(actual.values()) > 0
    assert all(max(k) < n or not v for k, v in actual.items())


def exponents():
    count = 0
    for a in (F(1), F(5, 4), F(4, 3), F(7, 5), F(3, 2)):
        for loss in [F(i, 3) for i in range(34)]+[9/a]:
            permanent = max((3+loss)/(3+a), loss/3)
            fresh = (3+loss)/4
            for gamma in (0, F(1, 4), F(2, 3), 1, 3/a, permanent, permanent/2, 10):
                g = min(permanent, F(gamma))
                t = (3+loss+g-min(a*g, 3))/4
                assert g == min(gamma, t)
                assert (t > fresh) == (gamma > 3 and loss > 9)
                if loss == 0:
                    assert t == max((3-gamma*(a-1))/4, 3/(3+a))
                w = min(a*g/3, F(1))
                d = min((t-g)/3, 1-w)
                e, f = t-g-3*d, t-1+d+w
                assert min(d, e, f) >= 0 and 3*f+e == loss
                for z in (F(1, 1000), F(1, 20), F(1, 3)):
                    b = max(F(0), w-z)
                    rank = 3*b/a
                    width = 1-d-b+f+z
                    assert b == 0 or rank < g
                    assert 2*(d+b) <= t <= width <= t+2*z
                    assert 3*(f+z)+e > loss and d+b <= 1
                    assert (3*d+e == 0) or gamma+3*d+e == t
                    count += 1
    return count


def cuts():
    count = 0
    for n, den in product(range(1, 36), (8, 9, 11, 12, 17, 27, 48, 64, 83, 100, 200, 1024)):
        q = min(n, den//4)
        size = [(n+i)//q for i in range(q)]
        triples = [(i, (i+j) % q, j) for i, j in product(range(q), repeat=2)]
        for axis in range(3):
            assert len({row[:axis]+row[axis+1:] for row in triples}) == q*q
        energy = sum(prod(size[x] for x in t) for t in triples)
        assert den*energy >= 2*n**3
        assert q*q*max(size)**3 <= 8*energy
        count += 1
    return count


def main():
    counts = resets(), exponents(), cuts()
    assert counts == (22425, 4200, 420), counts
    strassen()
    schedule()
    print("persistent gain: phases, exponent tuples, disjoint cuts", counts)
    print("mixed absolute clocks and padded decoding; bias 1/4, grouped 33/4, fresh 129/4")


if __name__ == "__main__":
    main()
