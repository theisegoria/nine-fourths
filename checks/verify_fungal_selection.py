"""Cross-check paired-founder formulas against direct pooling of ordered pairs."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement


def pooled(a, b, c, d, x):
    aa, ab, bb = (1 - x) ** 2, 2 * x * (1 - x), x**2
    output_a = 2 * a * aa + b * ab
    output_b = c * ab + 2 * d * bb
    return output_b / (output_a + output_b), (output_a + output_b) / 2


def patch_checks():
    for i, j in combinations_with_replacement(range(17), 2):
        x, y = F(i, 16), F(j, 16)
        m = (x + y) / 2
        variance = ((x - m)**2 + (y - m)**2) / 2
        total = 8 - 2 * (x + y)
        share = sum(t * (4 - 2*t) + t * (1 - t) for t in (x, y)) / total
        assert (share - m) * total == 2 * (m * (1 - m) - 3 * variance)
        if (i, j) == (4, 12):
            assert share == F(25, 48)
        if (i, j) == (2, 14):
            assert share == F(85, 192)


def main():
    patch_checks()
    cases = 0
    for a, b, c, d in product(range(1, 7), repeat=4):
        if c <= a or b <= d:
            continue
        z = F(c - a, b - d)
        last = None
        for i in range(17):
            x = F(i, 16)
            y, total = pooled(a, b, c, d, x)
            if last is not None and 2 * d < b + c <= 2 * a:
                assert total < last
            last = total
            if i in (0, 16):
                assert x == y
                continue
            r, s = x / (1 - x), y / (1 - y)
            assert s - z == (r - z) * (a + d * r) / (a + b * r)
            assert (r < s < z) or (z < s < r) or r == s == z
            cases += 1
    assert pooled(4, 2, 5, 1, F(1, 4)) == (F(8, 29), F(29, 8))
    print(f"{cases} mixed starts checked with exact fractions")


if __name__ == "__main__":
    main()
