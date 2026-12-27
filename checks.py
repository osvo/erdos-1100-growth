"""Exact checks for the shift construction. Python 3.10+, standard library."""
from collections import defaultdict
from itertools import combinations_with_replacement, product
from math import gcd, isqrt
from decimal import Decimal, localcontext
import json


def table(weights, multiplicative=False):
    row = [1 if multiplicative else 0]
    for a in weights:
        if multiplicative:
            row += [x*a for x in row]
        else:
            row += [x+a for x in row]
    return row


def neighbors(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    assert all(values[x] < values[y] for x, y in zip(order, order[1:]))
    return {(x, y) for x, y in zip(order, order[1:]) if not x & y}


def fibers(v, b):
    assert len(v) == len(b)
    sums = table(v)
    sub = table(b)
    groups = defaultdict(list)
    for i, s in enumerate(sums):
        groups[s].append(i)
    for group in groups.values():
        group.sort(key=sub.__getitem__)
        assert len({sub[i] for i in group}) == len(group)
    return groups


def transitions(v, b, d):
    assert d > 0 and min(v) >= 0
    assert all(x or y > 0 for x, y in zip(v, b))
    groups = fibers(v, b)
    return {s: (ids[-1], groups[s+d][0])
            for s, ids in groups.items() if s+d in groups
            and not ids[-1] & groups[s+d][0]}


def merge(v, b):
    scale = sum(map(abs, b)) + 1
    z = [scale*x+y for x, y in zip(v, b)]
    x, y, u = table(v), table(b), table(z)
    assert len(set(u)) == len(u)
    assert sorted(zip(x, y)) == [pair for _, pair in sorted(zip(u, zip(x, y)))]
    return z


def marker(v, b, d):
    k = len(v)
    z = merge(v+[d], b+[-1-sum(map(abs, b))])
    assert min(z) > 0
    output = neighbors(table(z))
    targets = {(a | 1 << k, c) for a, c in transitions(v, b, d).values()}
    assert targets <= output
    return len(targets), len(output)


def block(v, b, d, x, y, e):
    m = 1 + sum(v) + d
    r = 1 + sum(map(abs, b))
    new = transitions(v+[m*f for f in x], b+[r*f for f in y], d+m*e)
    targets = {s+m*t: (a | c << len(v), f | g << len(v))
               for (s, (a, f)), (t, (c, g)) in
               product(transitions(v, b, d).items(), transitions(x, y, e).items())}
    assert targets.items() <= new.items()
    return len(targets), len(new)


def layer(v, b, d):
    k = len(v)
    m = 1 + sum(v) + d
    D = (m-1)*d
    R = (m+1)*sum(v) + D + 1
    K = 1 + sum(map(abs, b))
    J = 1 + (1+K)*sum(map(abs, b))
    z = merge(v+[m*a for a in v]+[R, R+D], b+[-K*a for a in b]+[0, J])
    vals = table(z)
    pairs = neighbors(vals)
    classes = defaultdict(list)
    for s, (a, c) in transitions(v, b, d).items():
        classes[a.bit_count(), c.bit_count()].append((s, a, c))
    group = max(sorted(classes.values()), key=len)
    witness = []
    for (s, a, f), (t, c, g) in product(group, repeat=2):
        x = a | g << k | 1 << (2*k)
        y = f | c << k | 1 << (2*k+1)
        assert x.bit_count() == y.bit_count()
        assert (x, y) in pairs
        witness.append((s, t, x, y))
    assert len(set(w[2] for w in witness)) == len(group)**2
    return z, witness


def dyadic_audit():
    counts = dict(vectors=0, adjacent=0, buckets=0, max_bucket=0)
    for k, bound in [(1, 2), (2, 5), (3, 12), (4, 16), (5, 20)]:
        for w in combinations_with_replacement(range(1, bound+1), k):
            vals = table(w)
            if len(set(vals)) < len(vals):
                continue
            counts['vectors'] += 1
            pairs = neighbors(vals)
            counts['adjacent'] += len(pairs)
            buckets = defaultdict(list)
            for a, c in pairs:
                gap = vals[c]-vals[a]
                delta = 1 << (gap.bit_length()-1)
                v = tuple((2*k*u)//delta for u in w)
                iv = table(v)
                d = iv[c]-iv[a]
                assert k < d < 5*k
                buckets[delta, v, d].append((iv[a], a, c))
            for (_, v, d), row in buckets.items():
                found = transitions(v, w, d)
                assert all(found[s] == (a, c) for s, a, c in row)
                assert len(set(s for s, _, _ in row)) == len(row)
                counts['max_bucket'] = max(counts['max_bucket'], len(row))
            counts['buckets'] += len(buckets)
    return counts


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def interval_example(z, witness):
    # Decimal exponentials only suggest candidates. All assertions about
    # primality, order, interval and adjacent divisors use integer arithmetic.
    X = 10**10
    primes = []
    with localcontext() as ctx:
        ctx.prec = 45
        for w in z:
            x = Decimal(w-min(z)+1) / (120*(max(z)-min(z)+2))
            p = int(Decimal(X)*x.exp())
            while not is_prime(p):
                p += 1
            primes.append(p)
    assert len(set(primes)) == len(z)
    assert all(is_prime(p) and X <= p and 100*p <= 101*X for p in primes)
    products = table(primes, True)
    sums = table(z)
    perm = sorted(range(1 << len(z)), key=products.__getitem__)
    assert perm == sorted(perm, key=lambda a: (a.bit_count(), sums[a]))
    index = {a: i for i, a in enumerate(perm)}
    for _, _, a, b in witness:
        assert index[a]+1 == index[b] and gcd(products[a], products[b]) == 1
    j = witness[0][2].bit_count()
    count = sum(gcd(products[a], products[b]) == 1 and a.bit_count() == b.bit_count() == j
                for a, b in zip(perm, perm[1:]))
    return dict(X=X, primes=primes, j=j, adjacent_in_layer=count,
                construction=witness, divisors=len(products))


def main():
    instances = [([1], [1], 1), ([1, 2], [2, 1], 1),
                 ([1, 2, 2], [4, 2, 1], 1), ([1, 2, 4, 6], [1]*4, 3)]
    lower = [len(transitions(*w)) for w in instances]
    assert lower == [1, 2, 3, 6]
    z, witness = layer(*instances[-1])
    assert len(witness) == 4
    all_cases = instances + [([0, 0, 2, 2, 5], [1, 2, -8, -16, 32], 2)]
    return dict(lower=lower, example=transitions(*instances[-1]),
                markers=[marker(*w) for w in all_cases],
                blocks=[block(*x, *y) for x, y in product(all_cases, repeat=2)],
                layer_weights=z, prime_example=interval_example(z, witness),
                rounding=dyadic_audit())


if __name__ == '__main__':
    assert __debug__, "run without -O"
    print(json.dumps(main(), indent=2, sort_keys=True))
