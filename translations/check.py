"""Integer checks of the translated-gap bound. Python 3.10+ standard library."""
from bisect import bisect_right
from collections import defaultdict
from decimal import Decimal, localcontext
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

X = (760, 635, 141, 1)
Z = (950, 313, 9)
P = sum(z*x*y for z, x, y in zip(Z, X, X[1:]))
Q = sum(z*x*x for z, x in zip(Z, X))
W = sum(i*i for i in X)**2 * sum(i*i for i in Z)


def constant():
    assert (P, Q, W) == (486495724, 675108354, 1001965277823916950)
    # Compare the first two summands after taking fourth powers.
    margins = [6072511**4 * P**10 - 10**24 * W**5,
               2676900**4 * Q**10 - 10**24 * W**5,
               185839**7 - (6072511 + 2676900)**2 * 10**23]
    assert min(margins) > 0
    with localcontext() as ctx:
        ctx.prec = 60
        a, b = Decimal(W).sqrt()/P, Decimal(W).sqrt()/Q
        # For display only. The comparisons above use integers.
        rho = (a**Decimal('2.5') + b**Decimal('2.5'))**(Decimal(2)/7)
    return margins, str(rho)[:19]


def all_pairs(v):
    """Last item equals M_s multiplied by W^(k/2), an integer."""
    k = len(v)
    weights = [P**(k-c) * Q**c for c in range(k+1)]
    for labels in product(range(3), repeat=k):
        a = sum(t for t, i in zip(v, labels) if i == 1)
        b = sum(t for t, i in zip(v, labels) if i == 2)
        yield a, b, weights[labels.count(0)]


def check_vector(v):
    """Maximize the scaled left side for each of (A) and (B)."""
    k = len(v)
    best = defaultdict(int)
    intervals = []
    for a, b, weight in all_pairs(v):
        if a < b:
            intervals.append((b, a, weight))
        best[b-a, a] = max(best[b-a, a], weight)

    # (A) Weighted interval scheduling. Equal endpoints are compatible.
    intervals.sort()
    end = [b for b, _, _ in intervals]
    opt = [0]
    for i, (_, a, weight) in enumerate(intervals):
        j = bisect_right(end, a, hi=i)
        opt.append(max(opt[-1], opt[j]+weight))
    # (B) For each shift select a heaviest pair at each available start.
    totals = defaultdict(int)
    for (d, _), weight in best.items():
        totals[d] += weight
    assert opt[-1]**2 <= k*k*W**k
    assert max(totals.values())**2 <= W**k
    return opt[-1], max(totals.values())


def run():
    margins, approx = constant()
    rows = []
    for k in range(1, 7):
        count = max_a = max_b = 0
        for v in combinations_with_replacement(range(-2, 4), k):
            a, b = check_vector(v)
            count += 1
            max_a, max_b = max(max_a, a), max(max_b, b)
        rows.append(dict(k=k, sorted_vectors=count, largest_scaled_A=max_a,
                         largest_scaled_B=max_b))
    # Removing either restriction can invalidate the weighted inequality.
    no_separation = sum(w for a, b, w in all_pairs((1,)*6) if a < b)
    no_uniqueness = sum(w for a, b, w in all_pairs((0,)) if a == b)
    assert no_separation**2 > 36*W**6 and no_uniqueness**2 > W
    return dict(P=P, Q=Q, W=W, integer_margins=margins, rho_approx=approx,
                finite_checks=rows, hypotheses_negative_controls=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run Python with assertions enabled.")
    result = run()
    expected = Path(__file__).with_name('certificate.json')
    if expected.exists():
        assert result == json.loads(expected.read_text(encoding='utf-8'))
    print(json.dumps(result, indent=2))
