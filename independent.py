"""Independent integer audit of the finite claims in gaps1100.tex.

Does not import or execute any source program in the repository.
"""

import json
from itertools import combinations_with_replacement
from math import isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "checks.json"


def sums(w):
    z = [0] * (1 << len(w))
    for m in range(1, len(z)):
        lo = m & -m
        z[m] = z[m ^ lo] + w[lo.bit_length() - 1]
    return z


def pair_upper(v, disjoint):
    s = sums(v)
    starts = {}
    for a, b in disjoint:
        d = s[b] - s[a]
        if d > 0:
            starts[d] = starts.get(d, 0) | (1 << s[a])
    return max((bits.bit_count() for bits in starts.values()), default=0)


def upper_bounds():
    rows = []
    for k in (1, 2, 3, 4):
        r = isqrt((k + 1) ** (k + 1))
        disjoint = [(a, b) for a in range(1 << k) for b in range(1 << k) if not a & b]
        best, count, witness = 0, 0, None
        for v in combinations_with_replacement(range(r + 1), k):
            count += 1
            value = pair_upper(v, disjoint)
            if value > best:
                best, witness = value, v
        rows.append((k, r, count, best, witness))
    return rows


def h_witness(v, b, d):
    sv, sb = sums(v), sums(b)
    fibers = {}
    for m, value in enumerate(sv):
        fibers.setdefault(value, []).append(m)
    assert all(len({sb[m] for m in f}) == len(f) for f in fibers.values())
    ends = {x: (min(f, key=sb.__getitem__), max(f, key=sb.__getitem__))
            for x, f in fibers.items()}
    return sorted(s for s in fibers if s + d in fibers and not ends[s][1] & ends[s + d][0])


def primes_through(n):
    a = bytearray(n + 1)
    p = []
    for q in range(2, n + 1):
        if not a[q]:
            p.append(q)
            if q * q <= n:
                a[q * q::q] = b"\1" * ((n - q * q) // q + 1)
    return p


def prime_audit(data):
    example = data["prime_example"]
    pp = example["primes"]
    X = example["X"]
    assert len(pp) == 10 and len(set(pp)) == 10
    assert all(X <= p <= 101 * X // 100 for p in pp)
    trial = primes_through(isqrt(max(pp)))
    assert all(all(p % q for q in trial if q * q <= p) for p in pp)
    prod = [1] * 1024
    for mask in range(1, 1024):
        lo = mask & -mask
        prod[mask] = prod[mask ^ lo] * pp[lo.bit_length() - 1]
    assert len(set(prod)) == 1024
    order = sorted(range(1024), key=prod.__getitem__)
    assert all(order[i].bit_count() <= order[i + 1].bit_count() for i in range(1023))
    order_l4 = [m for m in order if m.bit_count() == 4]
    l4_pairs = [(a, b) for a, b in zip(order_l4, order_l4[1:]) if not a & b]
    assert len(l4_pairs) == 15
    weights = data["layer_weights"]
    ws = sums(weights)
    assert len({ws[m] for m in range(1024) if m.bit_count() == 4}) == 210
    assert order_l4 == sorted(order_l4, key=ws.__getitem__)
    assert order == sorted(range(1024), key=lambda m: (m.bit_count(), ws[m]))
    all_edges = set(zip(order, order[1:]))
    prescribed = []
    for s, t, a, b in example["construction"]:
        assert (a, b) in all_edges and not a & b
        assert a.bit_count() == b.bit_count() == 4
        prescribed.append((s, t, a, b))
    assert len({(s, t) for s, t, _, _ in prescribed}) == 4
    assert len({(a, b) for _, _, a, b in prescribed}) == 4
    return {"prime_count": len(pp), "divisors": len(prod), "layer4_pairs": len(l4_pairs),
            "prescribed": prescribed, "all_layer_order_matches_weights": True}


def main():
    data = json.loads(DATA.read_text(encoding="utf-8"))
    rows = upper_bounds()
    print("Independent ternary-pair upper bounds:")
    for row in rows:
        print(row)
    expected = [(1, 2, 3, 1), (2, 5, 21, 2), (3, 16, 969, 3), (4, 55, 455126, 6)]
    assert [row[:4] for row in rows] == expected
    examples = [((1,), (1,), 1), ((1, 2), (2, 1), 1),
                ((1, 2, 2), (4, 2, 1), 1), ((1, 2, 4, 6), (1, 1, 1, 1), 3)]
    for k, (v, b, d) in enumerate(examples, 1):
        starts = h_witness(v, b, d)
        print("h witness", k, starts)
        assert len(starts) == expected[k - 1][3]
    assert h_witness(*examples[-1]) == list(range(6))
    print("Prime example", prime_audit(data))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main()
