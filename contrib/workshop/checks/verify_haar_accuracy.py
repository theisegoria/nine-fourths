"""Check both weight conventions after a one-node deletion using exact Fourier polynomials.

Run next to verify_haar_samples.py using Python 3.10+.
"""
from functools import cache
from itertools import product
from verify_haar_samples import divide, phi


@cache
def deleted_sum(grid, frequency):
    p = [0] * grid
    for x in range(1, grid):
        p[frequency * x % grid] += 1
    _, r = divide(p, phi(grid))
    assert len(r) <= 1
    return r[0] if r else 0


def test(n):
    d = n**3
    for i, j, k, r, s, t in product(range(n), repeat=6):
        frequency = (n*n*i - n*s) + (n*j - t) + (k - n*n*r)
        actual = deleted_sum(d, frequency)
        target = d * int((i, j, k) == (r, s, t))
        assert actual - target == -1
        if d > 1:
            # After renormalizing, every wire entry is exact. Off wire
            # the value is -1/(d-1). Compare numerators over d-1.
            assert actual == (d - 1 if target else -1)
    print(f"n={n} nodes={d-1} entries={d*d} original-weight error=-1/{d}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    for size in range(1, 7):
        test(size)
