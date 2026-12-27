"""Exact checks for Redundant digits and coprime adjacent divisors.

Run with python3 -B highblocks/check.py.  Python 3.10+, standard library.
Option --emit prints a fresh certificate as JSON.  No primality testing
or floating-point eigenvalue routine is used.
"""
from collections import Counter
from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path
import sys

W = (1, 2, 3, 6, 12, 24)
Z = (2, 1, 4, -8, 16, -32)
L, D = 48, 16
STATES = [(0, 0, 0, 0, 0), (0, 0, 1, 0, 0),
          (1, 0, 0, 0, 1), (1, 0, 0, 0, 0)]


def sums(weights):
    values = [0]
    for w in weights:
        values += [v + w for v in values]
    return values


def transitions(w, z, radix, digit):
    """Generic breadth-first construction. Parallel arcs count separately."""
    assert len(w) == len(z) and min(w) > 0 and 0 < digit < radix
    primary, secondary = sums(w), sums(z)
    total = sum(w)
    assert set(primary) == set(range(total + 1)) and total >= radix - 1
    assert len(set(secondary)) == len(secondary)
    buckets = [[] for _ in range(total + 1)]
    for mask, val in enumerate(primary):
        buckets[val].append((secondary[mask], mask))
    top, bottom = list(map(max, buckets)), list(map(min, buckets))
    states = [(0, 0, 0, 0, 0)]
    rows = []
    for a, u, v, r, s in states:
        row = Counter()
        for x in range(total + 1):
            if top[x] != max(top[max(0, x-v):x+u+1]):
                continue
            for y in range(total + 1):
                carry, rem = divmod(a+digit+x-y, radix)
                if rem or top[x][1] & bottom[y][1]:
                    continue
                if bottom[y] != min(bottom[max(0, y-s):y+r+1]):
                    continue
                dest = (carry, (x+u)//radix, (total-x+v)//radix,
                        (y+r)//radix, (total-y+s)//radix)
                if dest not in states:
                    states.append(dest)
                row[dest] += 1
        rows.append(row)
    return states, [[row[t] for t in states] for row in rows]


def direct(w, z, radix, digit, m, order=False):
    """Enumerate whole subsets without reading or using local transitions."""
    scale = sum(map(abs, z)) + 2
    primary = [v * radix**h for h in range(m) for v in w]
    secondary = [v * scale**h for h in range(m) for v in z]
    step = digit * sum(radix**h for h in range(m))
    hi, lo = {}, {}
    for mask, (v, b) in enumerate(zip(sums(primary), sums(secondary))):
        if v not in hi or hi[v][0] < b:
            hi[v] = (b, mask)
        if v not in lo or lo[v][0] > b:
            lo[v] = (b, mask)
    starts = [t for t in hi if t+step in lo and not hi[t][1] & lo[t+step][1]]
    result = {"blocks": m, "subsets": 1 << len(primary), "eligible": len(starts)}
    if order:
        a = sums(primary + [step])
        b = sums(secondary + [-1-sum(map(abs, secondary))])
        data = sorted((v, b[i], i) for i, v in enumerate(a))
        assert all(x[:2] != y[:2] for x, y in zip(data, data[1:]))
        adj = {(x[2], y[2]) for x, y in zip(data, data[1:]) if not x[2] & y[2]}
        assert all((hi[t][1] + (1 << len(primary)), lo[t+step][1]) in adj
                   for t in starts)
        result["all_adjacent_disjoint_after_append"] = len(adj)
    return result


def matmul(A, B):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*B)]
            for row in A]


def characteristic(M):
    """Coefficients of det(XI-M) in ascending order by Leibniz expansion."""
    n = len(M)
    out = [0]*(n+1)
    for p in permutations(range(n)):
        inv = sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))
        c = [(-1)**inv]
        for i, j in enumerate(p):
            c = [-M[i][j]*x + int(i == j)*y for x, y in zip(c+[0], [0]+c)]
        out = [x+y for x, y in zip(out, c)]
    return out


def cubic(t):
    return t**3 - 20*t**2 + 13*t - 2


def verify():
    states, M = transitions(W, Z, L, D)
    assert states == STATES
    assert M == [[12, 1, 1, 7], [8, 2, 0, 6], [7, 1, 1, 4], [10, 1, 1, 6]]
    assert min(map(min, matmul(M, M))) > 0
    poly = characteristic(M)
    assert poly == [2, -15, 33, -21, 1]
    lower, upper = '1.6382603484', '1.6382603485'
    u, v = Fraction(lower)**6, Fraction(upper)**6
    assert 19 < u < v < 20 and cubic(u) < 0 < cubic(v)
    row, counts = [1, 0, 0, 0], []
    for _ in range(16):
        counts.append(sum(row[:2]))
        row = matmul([row], M)[0]
    assert counts[:4] == [1, 13, 251, 4853]
    for a, b, c, d in zip(counts, counts[1:], counts[2:], counts[3:]):
        assert 20*c - 13*b + 2*a == d
    checks = [direct(W, Z, L, D, m, m <= 2) for m in range(1, 4)]
    assert [d['eligible'] for d in checks] == counts[1:4]
    assert [d['all_adjacent_disjoint_after_append'] for d in checks[:2]] == [21, 296]
    # Include overlapping digit ranges with more than one extra unit.
    cases = 0
    negative_carry = False
    for w, z in [((1, 2, 3), (-1, 4, -2)), ((1, 1, 2, 4), (4, -8, 1, 2)),
                 ((1, 2, 4, 6), (2, 4, -8, 1))]:
        for radix in range(2, sum(w)+2):
            for digit in range(1, radix):
                st, A = transitions(w, z, radix, digit)
                negative_carry |= any(x[0] < 0 for x in st)
                r = [1]+[0]*(len(st)-1)
                for m in range(1, 4):
                    r = matmul([r], A)[0]
                    t = sum(n for n, state in zip(r, st) if state[0] == 0)
                    assert t == direct(w, z, radix, digit, m)['eligible']
                    cases += 1
    assert negative_carry
    return dict(weights=list(W), secondary=list(Z), radix=L, shift_digit=D,
                states=list(map(list, states)), matrix=M, charpoly_low_to_high=poly,
                beta_strict_bounds=[lower, upper], counts_m_0_to_15=counts,
                direct=checks, additional_cases=cases, negative_carry_seen=negative_carry)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions when running this checker.')
    cert = verify()
    if sys.argv[1:] == ['--emit']:
        print(json.dumps(cert, indent=2))
    else:
        assert not sys.argv[1:]
        assert json.loads(Path(__file__).with_name('certificate.json').read_text(
            encoding='utf-8')) == cert
        print('PASS', cert['direct'], 'additional cases:', cert['additional_cases'])
