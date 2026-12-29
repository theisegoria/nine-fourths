"""Exact real preimage certificates for the centred size-four torus."""
from itertools import combinations
from pathlib import Path

from sympy import I, Matrix, Rational, diag, eye, zeros


TARGET = Matrix([20, -20, -12, -7, -12, -10, -18, 12, -7, -16, 2, 8, 12, -4, -16])
PAIRS = [(j, k) for j in range(4) for k in range(j)]


def matrices(x):
    h = diag(*x[:3], -sum(x[:3]))
    for t, (j, k) in enumerate(PAIRS):
        h[j, k] = x[t+3]+I*x[t+9]
        h[k, j] = x[t+3]-I*x[t+9]
    u = diag(1, I, -1, -I)
    v = eye(4)[:, [1, 2, 3, 0]]
    # Twice the centred Laplacian, to keep integer arithmetic.
    lap = 6*h
    for g in (u, v):
        lap += g**2*h*(g.H)**2-2*(g*h*g.H+g.H*h*g)
    return h, lap.expand()


def coords(y):
    assert y == y.H and y.trace() == 0
    return Matrix(list(y.diagonal()[:3]) +
                  [y[j, k].as_real_imag()[part] for part in range(2) for j, k in PAIRS])


def field(x):
    h, lap = matrices(x)
    return coords((-I*(lap*h-h*lap)).expand())


def norm(m):
    return max(sum(abs(c) for c in row) for row in m.tolist())


def verify():
    assert field([1, -2, 1, 2, 1, -2, 1, 0, -2, 0, -1, 2, -1, 0, 1]) == TARGET
    basis = eye(15).columnspace()
    values = [field(v) for v in basis]
    slices = [Matrix.hstack(*(field(u+v)-a-b for v, b in zip(basis, values)))
              for u, a in zip(basis, values)]
    # Infinity norm bound for the full bilinear derivative.
    bound = max(sum(abs(c) for m in slices for c in m[i, :]) for i in range(15))
    lines = Path(__file__).with_name("torus_centres.txt").read_text().splitlines()
    assert len(lines) == 50
    lap = Matrix.hstack(*(coords(matrices(v)[1]) for v in basis))
    solve = lap.inv()
    rate = solve*TARGET
    eps = Rational(1, 10**8)
    boxes = []
    invariants = []
    accs = []
    for line in lines:
        x = Matrix(list(map(int, line.split())))/10**12
        assert x.shape == (15, 1)
        jac = sum((a*m for a, m in zip(x, slices)), zeros(15))
        inv = jac.inv()
        assert inv*jac == eye(15)
        value = field(x)
        assert jac*x == 2*value
        a = norm(inv)
        radius = 1/(2*a*bound)
        residual = norm(inv*(value-TARGET))
        margin = (3*radius/4-residual)/a
        assert margin > Rational(1, 10**8)
        # Sharpen the fixed-point enclosure by the contraction bound.
        r = min(radius, 2*(residual+a*eps))
        _, z = matrices(x)
        size = sum(abs(c)**2 for c in z)
        dz = 6*r*16
        assert 2*(size+dz**2) < 2000**2
        cas = (z*z*z).trace().expand()
        err = 6*dz*(size+dz**2)
        invariants.extend([(cas, err), (-cas, err)])
        acc = jac*rate
        uncertainty = bound*r*norm(rate)+(norm(jac)+bound*r)*norm(solve)*eps
        accs.extend([(acc[0], uncertainty), (-acc[0], uncertainty)])
        boxes.extend([(x, radius), (-x, radius)])
    for (x, r), (y, s) in combinations(boxes, 2):
        assert norm(x-y) > r+s
    for (x, r), (y, s) in combinations(invariants, 2):
        assert abs(x-y) > 150+r+s
    for (x, r), (y, s) in combinations(accs, 2):
        assert abs(x-y) > Rational(1, 25)+r+s
    assert norm(TARGET)+eps < 21
    # The flow preserves ||W||_F < 1000. Bound ||V||_F by 126
    # until time tau using Gronwall and exp(z) <= 1/(1-z).
    tau = Rational(4, 10**12)
    assert 4000*tau < Rational(1, 2)
    jerk = 4*126**2+4000**2*126
    assert Rational(1, 50)-jerk*tau > Rational(1, 100)
    assert bound == 160
    print("Cubic trace and first acceleration coordinate separate all branches")
    print(len(boxes), "disjoint regular branches, target radius 1/10^8")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()
