# SPDX-License-Identifier: MIT
"""Independent exact check of the mixed-resolution determinant."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations

# Sparse Laurent polynomials in exp(ix/2), exp(id/2) over Q[i,sqrt(2)].
# Key: powers of the exponentials, i, sqrt(2). Last two reduced to 0,1.

def monomial(a=0, b=0, i=0, r=0, v=1):
    return {(a, b, i, r): F(v)}


def add(*terms):
    ans = Counter()
    for t in terms:
        ans.update(t)
    return {z: v for z, v in ans.items() if v}


def scale(c, a):
    return {z: c*v for z, v in a.items() if c*v}


def mul(*terms):
    ans = monomial()
    for t in terms:
        nxt = Counter()
        for (a, b, i, r), v in ans.items():
            for (c, d, j, s), w in t.items():
                nxt[a+c, b+d, i ^ j, r ^ s] += v*w*(-1)**(i*j)*2**(r*s)
        ans = {z: v for z, v in nxt.items() if v}
    return ans


def det_mean(*rows):
    ans = Counter()
    for p in permutations(range(4)):
        inv = sum(i > j for k, i in enumerate(p) for j in p[k+1:])
        a = mul(*(row[j] for row, j in zip(rows, p)))
        for (u, v, i, r), c in a.items():
            assert u % 2 == 0 and abs(u) <= 14
            if u == 0:
                ans[0, v, i, r] += (-1)**inv*c
    return add(ans)


def trig(k, phase, sine):
    a, b = phase
    return add(monomial(k*a, k*b, sine, 0, F((-1)**sine, 2)),
               monomial(-k*a, -k*b, sine, 0, F(1, 2)))


def row_sub(u, v):
    return [add(x, scale(-1, y)) for x, y in zip(u, v)]


def rows(phase):
    r = monomial(r=1, v=F(1, 2))
    one = monomial()
    x = [trig(k, phase, t) for k in (1, 3) for t in (0, 1)]
    c = [[one, scale(-1, r), {}, scale(-1, r)],
         [scale(-1, r), one, r, {}]]
    p, q = [row_sub([scale(2, mul(x[i], z)) for z in x], c[i]) for i in (0, 1)]
    # Check against expansions of W[1,0]+W[0,2], W[1,2] and sqrt(2) Im x1.
    a, b, d, e = [trig(k, phase, j) for k in (2, 4) for j in (0, 1)]
    assert p == [a, add(b, r), add(a, d), add(b, e, r)]
    assert q == [add(b, r), scale(-1, a), add(e, scale(-1, b), scale(-1, r)),
                 add(a, scale(-1, d))]
    # Independent passive row in the original harmonics.
    z = [monomial(2*k*phase[0], 2*k*phase[1]) for k in range(4)]
    j = monomial(i=1)
    assert [scale(2, mul(monomial(3*phase[0], 3*phase[1]), w)) for w in x] == [
        add(z[2], z[1]), mul(j, add(z[1], scale(-1, z[2]))),
        add(z[3], z[0]), mul(j, add(z[0], scale(-1, z[3])))
    ]
    return p, q, x


def check():
    p, q, x = rows((1, 0))
    r, s, y = rows((1, 1))
    d, e = row_sub(r, p), row_sub(s, q)
    zero = [{}, {}, {}, {}]
    a, b = [trig(k, (0, 1), 1) for k in (1, 3)]
    mean = mul(trig(2, (0, 1), 1), trig(1, (0, 1), 0))
    assert mean == scale(F(1, 2), add(a, b))
    # Direct expansion of the top-row determinant in its 3 x 3 choices:
    # projected, full at -x, full at +y. The diagonal full choices never
    # contribute because only one mask can be active at a point.
    for i, row1 in enumerate([d, row_sub(zero, p), r]):
        for j, row2 in enumerate([e, row_sub(zero, q), s]):
            target = scale((0, -1, 1)[i]*(0, -1, 1)[j], mean)
            assert det_mean(row1, row2, x, y) == target
    # Bottom coefficient rows after stripping the 2B factors.
    c, t = trig(1, (1, 0), 0), trig(1, (1, 0), 1)
    cc, tt = trig(1, (1, 1), 0), trig(1, (1, 1), 1)
    assert add(mul(c, tt), scale(-1, mul(cc, t))) == a
    print("Real row identities, bottom wedge and nine exact Laurent minors passed")


def scalar_bounds():
    lo, hi = F(314, 100), F(22, 7)
    assert F(13*24, 468) == F(2, 3)
    assert F(13*27, 468) == F(3, 4)
    assert F(3, 4)-F(2, 3) == F(1, 12)
    overlap = 8*(F(1, 2)-F(1, 50)-F(1, 12))
    assert overlap == F(238, 75) > 3
    x, y = 2*lo/39, 3*hi/52
    assert F(24, 468) == F(2, 39) and F(27, 468) == F(3, 52)
    assert 0 < x < y < 3*y/2 < 1
    assert (x-x**3/6)*(1-(y/2)**2/2) > F(3, 20)
    assert 3*x/2-(3*x/2)**3/6 > F(1, 5)
    assert F(42*24, 27**2+12**2) > 1
    assert F(9**2, 27**2+9**2) == F(1, 10)
    arm = F(2, 6)*4*F(1, 8)*(1-F(1, 16))
    assert arm == F(5, 32)
    lower = arm/3/10/5*F(3, 20)*3
    assert lower == F(3, 6400) > F(1, 4000)
    gap = lo*(F(2, 3)-F(1, 2)-F(1, 50))
    assert F(13, 2000)**2*(45**2+27**2+12**2) < gap**2
    assert F(1, 468) < F(2, 137) == 1/(1+F(3, 2)*45)
    print("Mask margins, local agreement and signed lower bound", lower)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable verification assertions.")
    check()
    scalar_bounds()
