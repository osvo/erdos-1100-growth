"""Finite upper certificates for the shift parameter h(1),...,h(4)."""
from itertools import combinations_with_replacement
from math import comb, isqrt


def unrestricted(v):
    """All (start,end) pairs of attainable disjoint subsets, no tie rule."""
    pairs = {(0, 0)}
    for a in v:
        # The new coordinate belongs to neither subset, to A only or to B only.
        pairs = pairs | {(x+a, y) for x, y in pairs} | {(x, y+a) for x, y in pairs}
    counts = {}
    for s, t in pairs:
        if t > s:
            counts[t-s] = counts.get(t-s, 0) + 1
    # Not imposing the finite bound on the shift only enlarges the maximum.
    return max(counts.values(), default=0)


def certificate(k):
    R = isqrt((k+1)**(k+1))
    num = best = 0
    for v in combinations_with_replacement(range(R+1), k):
        num += 1
        best = max(best, unrestricted(v))
    assert num == comb(R+k, k)
    return k, R, num, best


if __name__ == '__main__':
    assert __debug__, "run without -O"
    print("k,bound,profiles,upper")
    for k in range(1, 5):
        print(*certificate(k), sep=',', flush=True)
