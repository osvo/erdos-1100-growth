"""Independent exact checks for the amplification theorem.

All arithmetic is integer. No network access or external packages are used.
"""

from __future__ import annotations

from collections import defaultdict
from itertools import combinations
from math import isqrt
from random import Random


def sums(weights):
    out = [0] * (1 << len(weights))
    for mask in range(1, len(out)):
        low = mask & -mask
        out[mask] = out[mask ^ low] + weights[low.bit_length() - 1]
    return out


def pairs(weights):
    total = sums(weights)
    if len(set(total)) != len(total):
        return None
    order = sorted(range(len(total)), key=total.__getitem__)
    return [(a, b, total[b] - total[a]) for a, b in zip(order, order[1:]) if not a & b]


def fiber_extrema(v, b):
    primary, secondary = sums(v), sums(b)
    fibers = defaultdict(list)
    for mask, s in enumerate(primary):
        fibers[s].append(mask)
    for members in fibers.values():
        assert len({secondary[m] for m in members}) == len(members)
    return {
        s: (min(members, key=secondary.__getitem__),
            max(members, key=secondary.__getitem__))
        for s, members in fibers.items()
    }


def h_transitions(v, b, d):
    ext = fiber_extrema(v, b)
    return {s for s in ext if s + d in ext and not ext[s][1] & ext[s + d][0]}


def verify_lift(v, b, d):
    transitions = h_transitions(v, b, d)
    if not transitions:
        return
    # c < -(max old b-sum - min old b-sum).
    old_b = sums(b)
    span = max(old_b) - min(old_b)
    c = -(span + 1)
    new_b = b + (c,)
    sec = sums(new_b)
    q = max(sec) - min(sec) + 1
    q = max(q, max((-x // vi + 2 for vi, x in zip(v + (d,), new_b) if vi > 0), default=1))
    lifted = tuple(q * vi + bi for vi, bi in zip(v + (d,), new_b))
    assert all(x > 0 for x in lifted)
    lifted_sums = sums(lifted)
    assert len(set(lifted_sums)) == len(lifted_sums)
    order = sorted(range(len(lifted_sums)), key=lifted_sums.__getitem__)
    adjacent = set(zip(order, order[1:]))
    ext = fiber_extrema(v, b)
    bit = 1 << len(v)
    for s in transitions:
        assert (ext[s][1] | bit, ext[s + d][0]) in adjacent
        assert not ((ext[s][1] | bit) & ext[s + d][0])


def verify_rate(weights, verify_lifting=False):
    k = len(weights)
    original = pairs(weights)
    if original is None:
        return None
    grouped = defaultdict(list)
    for a, b, gap in original:
        delta = 1 << (gap.bit_length() - 1)
        grouped[delta].append((a, b, gap))
    for delta, entries in grouped.items():
        v = tuple((2 * k * wi) // delta for wi in weights)
        vs = sums(v)
        ext = fiber_extrema(v, weights)
        by_shift = defaultdict(list)
        for a, b, gap in entries:
            d = vs[b] - vs[a]
            assert k < d < 5 * k, (weights, delta, a, b, d)
            assert ext[vs[a]][1] == a
            assert ext[vs[b]][0] == b
            assert not a & b
            by_shift[d].append((a, b, vs[a]))
        for d, occurrences in by_shift.items():
            assert len({s for _, _, s in occurrences}) == len(occurrences)
            found = h_transitions(v, weights, d)
            assert {s for _, _, s in occurrences} <= found
        if verify_lifting and by_shift:
            d = max(by_shift, key=lambda x: len(by_shift[x]))
            verify_lift(v, weights, d)
    return len(original), len(grouped)


def verify_product():
    v1, b1, d1 = (0, 1, 2), (1, 2, 4), 1
    v2, b2, d2 = v1, b1, d1
    first = h_transitions(v1, b1, d1)
    second = h_transitions(v2, b2, d2)
    m = sum(v1) + d1 + 1
    v = v1 + tuple(m * x for x in v2)
    b = b1 + tuple(16 * x for x in b2)
    product = h_transitions(v, b, d1 + m * d2)
    expected = {s1 + m * s2 for s1 in first for s2 in second}
    assert expected <= product
    return len(first), len(second), len(expected), len(product)


def sieve(limit):
    composite = bytearray(limit + 1)
    out = []
    for n in range(2, limit + 1):
        if not composite[n]:
            out.append(n)
            if n * n <= limit:
                composite[n * n::n] = b"\1" * ((limit - n * n) // n + 1)
    return out


def verify_primes(weights):
    k = len(weights)
    t = k + 1
    upper = 1 << (t * max(weights) + 1)
    divisors_to_test = sieve(isqrt(upper))
    primes = []
    for wi in weights:
        lower = 1 << (t * wi)
        p = lower + 1
        while True:
            if all(p % q for q in divisors_to_test if q * q <= p):
                break
            p += 2
        assert lower < p < 2 * lower
        primes.append(p)
    assert len(set(primes)) == k
    prime_products = [1] * (1 << k)
    for mask in range(1, len(prime_products)):
        low = mask & -mask
        prime_products[mask] = prime_products[mask ^ low] * primes[low.bit_length() - 1]
    old_order = sorted(range(1 << k), key=sums(weights).__getitem__)
    new_order = sorted(range(1 << k), key=prime_products.__getitem__)
    assert old_order == new_order
    return primes, len(pairs(weights))


def verify_layer():
    v = (3, 12, 18, 6)
    b = (30, 10, -28, -22)
    d = 9
    ext = fiber_extrema(v, b)
    good = h_transitions(v, b, d)
    by_sizes = defaultdict(list)
    for s in good:
        by_sizes[(ext[s][1].bit_count(), ext[s + d][0].bit_count())].append(s)
    sizes, chosen = max(by_sizes.items(), key=lambda item: len(item[1]))
    assert len(chosen) == 2
    k = len(v)
    V = sum(v)
    M = V + d + 1
    D = (M - 1) * d
    R = (M + 1) * V + D + 1
    primary = v + tuple(M * x for x in v) + (R, R + D)
    for K in range(1, 100):
        old_secondary = b + tuple(-K * x for x in b)
        try:
            fiber_extrema(primary[:2 * k], old_secondary)
            break
        except AssertionError:
            pass
    else:
        raise AssertionError("No suitable K found")
    old_sums = sums(old_secondary)
    J = max(old_sums) - min(old_sums) + 1
    secondary = old_secondary + (0, J)
    fiber_extrema(primary, secondary)
    sec_sums = sums(secondary)
    Qscale = max(sec_sums) - min(sec_sums) + 1
    raw = tuple(Qscale * x + y for x, y in zip(primary, secondary))
    assert len(set(sums(raw))) == 1 << (2 * k + 2)
    common = 1 - min(raw)
    positive = tuple(x + common for x in raw)
    assert min(positive) > 0
    j = sum(sizes) + 1
    layer_masks = [mask for mask in range(1 << (2 * k + 2)) if mask.bit_count() == j]
    layer_sums = sums(positive)
    order = sorted(layer_masks, key=layer_sums.__getitem__)
    adjacent = set(zip(order, order[1:]))
    ps = sums(primary)
    bs = sums(secondary)
    found = []
    for s in chosen:
        for t in chosen:
            target = R + s + M * (t + d)
            fiber = [mask for mask, value in enumerate(ps) if value == target]
            P = ext[s][1] | (ext[t + d][0] << k) | (1 << (2 * k))
            Q = ext[s + d][0] | (ext[t][1] << k) | (1 << (2 * k + 1))
            assert all(mask & (3 << (2 * k)) in (1 << (2 * k), 1 << (2 * k + 1)) for mask in fiber)
            assert P in fiber and Q in fiber
            assert (P, Q) in adjacent
            assert not P & Q
            assert P.bit_count() == Q.bit_count() == j
            assert max(bs[x] for x in fiber if x & (1 << (2 * k))) < min(
                bs[x] for x in fiber if x & (1 << (2 * k + 1)))
            found.append((s, t, target))
    assert len({t for _, _, t in found}) == len(found)
    return sizes, chosen, (M, D, R, K, J, Qscale, common), found


def main():
    print("Product", verify_product())
    print("Prime realization", verify_primes((2, 4, 5, 8)))
    print("Layer", verify_layer())
    for k in range(1, 5):
        bound = isqrt(k**k)
        best = 0
        winners = []
        checked = 0
        for w in combinations(range(1, bound + 1), k):
            result = verify_rate(w, verify_lifting=(checked % 127 == 0))
            if result is None:
                continue
            checked += 1
            g, _ = result
            if g > best:
                best, winners = g, [w]
            elif g == best and len(winners) < 5:
                winners.append(w)
        print("Exhaustive", k, "bound", bound, "valid", checked, "g", best, "witnesses", winners)

    hard = [
        (1, 2, 4, 8, 16, 32),
        (1, 3, 7, 15, 31, 63),
        (1, 2, 3, 5, 8, 13),
        (17, 23, 29, 31, 37, 41),
        (101, 203, 409, 821, 1643, 3299),
        (103, 211, 421, 839, 1693, 3391),
    ]
    random = Random(195)
    for _ in range(2000):
        hard.append(tuple(sorted(random.sample(range(1, 201), 6))))
    valid = 0
    max_g = 0
    max_scales = 0
    for w in hard:
        result = verify_rate(w, verify_lifting=(valid % 31 == 0))
        if result is not None:
            valid += 1
            max_g = max(max_g, result[0])
            max_scales = max(max_scales, result[1])
    print("Hard/sample", len(hard), "valid", valid, "max_g", max_g, "max_scales", max_scales)

    # Mixed signs stress the epsilon/positive-weight step. Zero primary
    # coordinates always get a strictly positive secondary weight.
    mixed_valid = 0
    mixed_transitions = 0
    for _ in range(3000):
        k = random.randrange(1, 6)
        v = tuple(random.randrange(4) for _ in range(k))
        b = tuple(random.randrange(1, 10) if vi == 0 else random.randrange(-9, 10)
                  for vi in v)
        if not sum(v):
            continue
        try:
            fiber_extrema(v, b)
        except AssertionError:
            continue
        mixed_valid += 1
        for d in range(1, sum(v) + 1):
            mixed_transitions += len(h_transitions(v, b, d))
            verify_lift(v, b, d)
    print("Mixed secondary", "valid", mixed_valid, "transition witnesses", mixed_transitions)


if __name__ == "__main__":
    main()
