"""Reproduce the carry tables, exact rate comparisons, and divisor example.

Run python3 -B check.py from any directory. No third-party packages are needed.
Use --emit to print the complete JSON certificate.
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

BASE54 = (1, 2, 4, 8, 16, 22)
BASE14 = (1, 2, 3, 7)


def subset_sums(weights):
    values = [0]
    for w in weights:
        values += [x + w for x in values]
    return values


def table(weights, digit, sign):
    radix = sum(weights) + 1
    classes = [[] for _ in range(radix)]
    for mask, x in enumerate(subset_sums(weights)):
        classes[x].append(mask)
    assert all(classes)
    P = [max(g, key=lambda m: sign*m) for g in classes]
    Q = [min(g, key=lambda m: sign*m) for g in classes]
    if weights == BASE54:
        hi = [t + 10*(t >= 22) for t in range(54)]
        lo = [t + 10*(t >= 32) for t in range(54)]
        assert (P, Q) == ((hi, lo) if sign > 0 else (lo, hi))
    cells = [[[], []], [[], []]]
    for c in (0, 1):
        for a in range(radix):
            carry, u = divmod(a + c + digit, radix)
            if not (P[a] & Q[u]):
                cells[c][carry].append(a)
    return {"digits": cells, "matrix": [list(map(len, row)) for row in cells]}


def multiply(A, B):
    return [[sum(A[i][h]*B[h][j] for h in range(2)) for j in range(2)]
            for i in range(2)]


def direct(weights, digits, signs):
    """Enumerate the full order and locate the predicted adjacent pairs."""
    r, n, blocks = 1 + sum(weights), len(weights), len(digits)
    v = [w*r**j for j in range(blocks) for w in weights]
    b = [signs[j] * 2**(n*j+i) for j in range(blocks) for i in range(n)]
    d = sum(t*r**j for j, t in enumerate(digits))
    B = 1 + sum(map(abs, b))
    extra = 1 << (blocks*n)
    primary = subset_sums(v)
    secondary = subset_sums(b)
    U, D = {}, {}
    for mask, s in enumerate(primary):
        if s not in U or secondary[mask] > secondary[U[s]]:
            U[s] = mask
        if s not in D or secondary[mask] < secondary[D[s]]:
            D[s] = mask
    assert len(U) == r**blocks == len(D)
    bridges = [(U[s] + extra, D[s+d]) for s in U
               if s+d in D and (U[s] & D[s+d]) == 0]
    W = [2*B*x + y for x, y in zip(v + [d], b + [-B])]
    assert min(W) > 0
    F = subset_sums(W)
    order = sorted(range(len(F)), key=F.__getitem__)
    assert all(F[x] < F[y] for x, y in zip(order, order[1:]))
    position = {mask: rank for rank, mask in enumerate(order)}
    assert len(set(bridges)) == len(bridges)
    for x, y in bridges:
        assert x & y == 0 and position[x]+1 == position[y]
    return {"coordinates": len(W), "subsets": len(F), "predicted": len(bridges),
            "full_count": sum(x & y == 0 for x, y in zip(order, order[1:]))}, order, bridges


PRIME_DATA = [
    (7, 0, 0), (47, 0, 0), (2399, 0, 0), (5764799, 0, 0),
    (3961679, 23, 3), (17779785, 38, 13), (25379591, 127, 3),
    (19196535, 279, 13), (21964363, 582, 3), (28754643, 1188, 23),
    (24643295, 2401, 3), (23624113, 3310, 3), (22141605, 1611, 13),
]

def certified_prime(k, t, a):
    if t == 0:
        assert k >= 2 and not any(k % i == 0 for i in range(2, isqrt(k)+1))
        return k
    assert 0 < k < 2**t and k % 2
    p = (k << t) + 1
    assert pow(a, (p-1)//2, p) == p-1
    # For every prime ell | p, ord_ell(a) divides k*2^t but not k*2^(t-1).
    # Thus ell >= 1+2^t > sqrt(p). This proves p is prime.
    return p


def prime_example(order, bridges):
    primes = [certified_prime(*w) for w in PRIME_DATA]
    assert len(set(primes)) == 13
    D = [1]
    for p in primes:
        D += [p*x for x in D]
    by_value = sorted(range(len(D)), key=D.__getitem__)
    assert by_value == order
    coprime = set()
    for x, y in zip(by_value, by_value[1:]):
        assert D[x] < D[y]
        ok = gcd(D[x], D[y]) == 1
        assert ok == (x & y == 0)
        if ok:
            coprime.add((x, y))
    assert set(bridges) <= coprime
    assert (len(coprime), len(bridges)) == (370, 296)
    return {"prime_certificates": [list(p) for p in PRIME_DATA],
            "product_bits": D[-1].bit_length(), "divisors": len(D),
            "all_coprime_adjacencies": len(coprime), "constructed": len(bridges),
            "same_order_as_integer_weights": True}


def verify():
    even, odd = table(BASE54, 43, 1), table(BASE54, 10, -1)
    M, N = even["matrix"], odd["matrix"]
    J = [[0, 1], [1, 0]]
    C = multiply(M, J)
    assert M == [[5, 16], [3, 8]] and N == multiply(J, C)
    assert C == [[16, 5], [8, 3]]
    assert C[0][0]+C[1][1] == 19 and 16*3-5*8 == 8
    assert multiply(M, N) == multiply(C, C) == [[296, 95], [152, 49]]
    for c in (0, 1):
        for z in (0, 1):
            assert sorted((t + 43 + c) % 54 for t in even["digits"][c][z]) == (
                odd["digits"][1-c][1-z])
    counts = [1, 16]
    T = [[1, 0], [0, 1]]
    for j in range(1, 51):
        T = multiply(T, C)
        if j > 1:
            counts.append(19*counts[-1] - 8*counts[-2])
        assert T[0][0] == counts[j]
    lower, upper = Fraction(162729, 100000), Fraction(162730, 100000)
    polynomial = lambda x: x**2 - 19*x + 8
    assert polynomial(lower**6) < 0 < polynomial(upper**6)
    assert lower*lower > lower + 1
    assert polynomial(16) < 0 and polynomial(0) > 0
    assert 9*5 < 7**2  # 3 sqrt(5) < 7, hence phi^4 < 7.
    assert (7**3 + 8)**2 < 19**2 * 7**3  # polynomial(7^(3/2)) < 0
    full, order, bridges = direct(BASE54, [43, 10], [1, -1])
    assert full["predicted"] == counts[2]
    actual = prime_example(order, bridges)
    small = table(BASE14, 5, 1)
    assert small["digits"] == [[[0, 2, 3, 4], [9, 10, 11]],
                                [[0, 1, 2, 3], [8, 9, 10]]]
    small_direct = []
    for k in range(1, 5):
        s, _, _ = direct(BASE14, [5]*k, [1]*k)
        assert s["predicted"] == 4*7**(k-1)
        small_direct.append(s)
    return {"even": even, "odd": odd, "C": C, "bridge_counts_m_1_to_10": counts[2:21:2],
            "base54_full": full, "prime_example": actual,
            "beta_interval": [str(lower), str(upper)],
            "base14": small, "base14_full": small_direct}


if __name__ == "__main__":
    certificate = verify()
    if sys.argv[1:] == ["--emit"]:
        print(json.dumps(certificate, indent=2))
    elif sys.argv[1:]:
        raise SystemExit("Usage: python3 -B check.py [--emit]")
    else:
        expected = json.loads(Path(__file__).with_name("certificate.json").read_text("utf-8"))
        if certificate != expected:
            raise SystemExit("Certificate mismatch")
        print("Carry matrices, polynomial bounds and full-order checks passed.")
        print("13 certified primes, 8192 divisors, 370 coprime adjacencies, 296 constructed.")
