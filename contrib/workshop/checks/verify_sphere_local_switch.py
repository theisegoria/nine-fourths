"""Exact checks of the local switching argument. Standard library only."""
from fractions import Fraction as F
from itertools import combinations, product


def mixtures():
    """Check the nested-set formulas, including exact ties and zero masses."""
    count = 0
    for p in product(range(5), repeat=5):
        if sum(p) == 0:
            continue
        p = [F(x, sum(p)) for x in p]
        n = len(p)
        active = [j for j in range(n) if p[j]]
        q = len(active)
        got = [0]*n
        selected = {}
        for r in range(1, q+1):
            for subset in combinations(range(n), r):
                outer = max((p[j] for j in range(n) if j not in subset), default=0)
                weight = r*max(0, min(p[j] for j in subset)-outer)
                if weight == 0:
                    continue
                assert r not in selected
                selected[r] = (subset, weight)
                for j in subset:
                    got[j] += weight/r
        assert got == p
        assert sum(weight for _, weight in selected.values()) == 1
        previous = set()
        for subset, _ in selected.values():
            assert previous < set(subset)
            previous = set(subset)
        for j in active:
            if p[j] >= F(1, q):
                assert any(j in subset and weight >= F(1, q*q)
                           for subset, weight in selected.values())
        count += 1
    return count


def rounding():
    """Test perturbation and rounding with b=1 and entry differences ≤1/2."""
    count = 0
    for row1 in product(range(-5, 6, 2), repeat=2):
        for row2 in product(range(-5, 6, 2), repeat=2):
            x, y = row1
            u, v = row2
            g2 = x*x+y*y+u*u+v*v
            det = x*v-y*u
            # Restrict to smaller singular value ≤1.
            if g2 > 2 and det*det > g2-1:
                continue
            for shift in product((-1, 1), repeat=4):
                xt, yt, ut, vt = [r+F(s, 2) for r, s in zip(row1+row2, shift)]
                a, b = max([(xt, yt), (ut, vt)], key=lambda z: z[0]**2+z[1]**2)
                m, n = round(a), round(b)
                if m == n == 0:
                    m = 1
                # Oriented products with the two original rows ≤6.
                assert max((m*y-n*x)**2, (m*v-n*u)**2) <= 36*(m*m+n*n)
                count += 1
    return count


def switching_example():
    """Rational spin ladder, conjugate to the Hermitian basis by diagonal scaling."""
    for n in range(2, 17):
        j = F(n-1, 2)
        # On E_{r,r}, L acts as a weighted second difference.
        zsq = [(r-j)**2 for r in range(n)]
        p = [x-j*(j+1)/3 for x in zsq]
        assert sum(p) == 0
        edges = [(r+1)*(n-1-r) for r in range(n-1)]
        flux = [0] + [d*(zsq[r+1]-zsq[r]) for r, d in enumerate(edges)] + [0]
        assert [flux[r]-flux[r+1] for r in range(n)] == [6*x for x in p]
        # R=(S_+ + S_-)/2, with S_+ having unit subdiagonal.
        entries = [(p[r]-p[r+1])/2 for r in range(n-1)]
        assert any(entries) == (n >= 3)


def exponents():
    """Powers of 1/t for t=N^(-1/23)."""
    for count, k, tolerance in ((6, 10, 3), (14, 8, 1)):
        amplitude = 7-F(count, 2)
        assert k-tolerance == 7
        assert k+amplitude-7 <= 7
        assert k < F(23, 2)
        assert 2*k-amplitude == 16
        assert min(F(3, 2)-F(7, 23), 2-F(k+amplitude, 23),
                   F(1, 2)+F(2*k-amplitude, 23)) == F(55, 46)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    exponents()
    switching_example()
    print('Switching example and the zero control passed at N=2..16')
    print(f"Exact powers, {mixtures()} probability vectors and {rounding()} row tests passed")
