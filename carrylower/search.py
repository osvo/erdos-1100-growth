"""Explore a family of blocks by exact integer counts and approximate ranking.

Before the last coordinate the weights are 1, 2, ..., 2**(k-2).
The extra weight w ranges from half their radix to the whole radix.
The two tested patterns are constant digits, and pairs of complementary
digits with opposite secondary orders. This search is not an upper bound
for other constructions. Run check.py for the proof's exact certificate.
"""
from math import sqrt


def candidates(k, w):
    B = 1 << (k-1)
    L = B + w
    P = [t if t < w else B+t-w for t in range(L)]
    Q = [t if t < B else B+t-w for t in range(L)]
    counts = [0]*(2*L+1)
    for x, mask in enumerate(P):
        for y, other in enumerate(Q):
            if not (mask & other):
                counts[L+y-x] += 1
    # For a start t and shift d the unwrapped difference is d-carry*L.
    for d in range(L):
        a, b = counts[L+d], counts[d]
        c, e = counts[L+d+1], counts[d+1]
        same = (a+e+sqrt((a-e)**2+4*b*c))/2
        alt = (b+c+sqrt((b-c)**2+4*a*e))/2
        yield max(same, alt)**(1/k), w, d, ("alternate" if alt > same else "constant"), (a,b,c,e)


if __name__ == "__main__":
    best = []
    for k in range(2, 10):
        B = 1 << (k-1)
        row = max(z for w in range(B//2, B+1) for z in candidates(k, w))
        best.append((row[0], k, *row[1:]))
        print("k =", k, " best tested pattern", row)
    print("Highest score in this search:", max(best))
