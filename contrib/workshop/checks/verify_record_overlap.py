"""Independent exhaustive test of the finite word combinatorics. Python 3.10+."""
from itertools import product


def test(N, alphabet=(2, 3, 5), max_len=3):
    assignments = [dict(zip(alphabet, x, strict=True))
                   for x in product(range(N), repeat=len(alphabet))]
    lists = [p for d in range(max_len + 1) for p in product(alphabet, repeat=d)]
    words = {p: [tuple(x[i] for i in p) for x in assignments] for p in lists}
    for p, q in product(lists, repeat=2):
        pairs = set(zip(words[p], words[q], strict=True))
        assert len(pairs) == N ** len(set(p) | set(q))
        # A function exists iff each observed source has a single target.
        functional = len(pairs) == len(set(words[p]))
        assert functional == (N == 1 or set(q) <= set(p))
        if set(p).isdisjoint(q) and len(set(p)) == len(p) and len(set(q)) == len(q):
            assert len(pairs) == N ** (len(p) + len(q))
    print(f"N={N} checked {len(lists)**2} ordered pairs over modes {alphabet}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions execute")
    for n in range(1, 6):
        test(n)
