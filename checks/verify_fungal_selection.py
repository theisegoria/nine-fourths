"""Cross-check paired-founder formulas against direct pooling of ordered pairs."""
from fractions import Fraction as F
from itertools import product


def pooled(a, b, c, d, x):
    aa, ab, bb = (1 - x) ** 2, 2 * x * (1 - x), x**2
    output_a = 2 * a * aa + b * ab
    output_b = c * ab + 2 * d * bb
    return output_b / (output_a + output_b), (output_a + output_b) / 2


def main():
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
