"""Exact checks for Pairing complements in the coprime divisor problem."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path
import json


def norm2(row):
    return sum(x*x for x in row)


def squared_row(a, b):
    return F(a*a, a*a+b*b), F(b*b, a*a+b*b)


SCALE = 100000
J00, J01, J11 = (F(x, SCALE) for x in (39663, 14712, 48100))
W0, W1 = F(133705, SCALE), F(116604, SCALE)
J = [[J00, J01], [J01, J11]]


def constants():
    x, z = (767, 627, 134, 1), (952, 307, 9)
    P = sum(a*b*c for a, b, c in zip(x, x[1:], z))
    Q = sum(a*a*c for a, c in zip(x, z))
    W = norm2(x)**2 * norm2(z)
    assert (P, Q, W) == (483620100, 680903335, 999383598372656250)
    r2, s2 = squared_row(75, 68)
    t2, u2 = squared_row(91, 50)
    l2, m2 = squared_row(35, 16)
    det = J00*J11-J01**2
    assert J00 > 0 and det > 0
    eta = (J11*W0**2 - 2*J01*W0*W1 + J00*W1**2)/det
    assert eta == F(235106677411957, 42283683900000)
    # The off-diagonal entry of L requires a fourth power.
    margins = {
        'p^2 w0^5 - 1': F(P*P, W)*W0**5-1,
        'q^2 w1^5 - 1': F(Q*Q, W)*W1**5-1,
        'L00^2 - J00^2': r2*s2*t2*l2-J00**2,
        'L01^4 - J01^4': r2*s2**3*u2**2*m2-J01**4,
        'L11^2 - J11^2': r2**2*t2-J11**2,
        'upper^14 - eta^5': F(184546, SCALE)**14 - eta**5
    }
    assert min(margins.values()) > 0
    return dict(P=P, Q=Q, W=W, determinant=str(det), eta=str(eta),
                strict_margins={name: str(val) for name, val in margins.items()})


def product_entry(c, d, k):
    out = 1
    for i in range(k):
        out *= J[(c >> i) & 1][(d >> i) & 1]
    return out


def family_checks(values, k, family, gaps):
    """Check both recovery rules and the final quadratic form on one family."""
    full = (1 << k)-1
    support = [full ^ (a | b) for a, b in family]
    assert len({values[c] for c in support}) == len(family)
    seen = defaultdict(list)
    choices = defaultdict(set)
    energy, terms = 0, 0
    for (a, b), c in zip(family, support):
        for (a2, b2), d in zip(family, support):
            energy += product_entry(c, d, k)
            if gaps and (c.bit_count() != d.bit_count() or
                         values[b]-values[a] > values[b2]-values[a2]):
                continue
            terms += 1
            e, r = c ^ d, c & ~d
            x, y = a | r, b | r
            assert x & y == r
            assert (x ^ r, y ^ r) == (a, b)
            assert d & c == c ^ r
            assert d & ~c not in choices[x, y]
            choices[x, y].add(d & ~c)
            p, q = values[x], values[y]
            assert p+q == values[a2]+values[b2]+values[e]
            if gaps:
                assert p < q
                assert 2*p-values[e] >= 2*values[a2]
                assert 2*q-values[e] <= 2*values[b2]
                assert all(q <= lo or hi <= p for lo, hi in seen[e])
            else:
                assert 2*p-values[e] == 2*values[a2]
                assert all(p != lo for lo, _ in seen[e])
            seen[e].append((p, q))
    assert energy <= (k*(k+1) if gaps else 1)
    return terms


def grid():
    count = dict(vectors=0, gap_families=0, shift_families=0, terms=0)
    for k in range(1, 6):
        for v in combinations_with_replacement(range(-2, 4), k):
            count['vectors'] += 1
            values = [0]
            for w in v:
                values += [s+w for s in values]
            intervals, shifts = [], defaultdict(dict)
            for a, x in enumerate(values):
                for b, y in enumerate(values):
                    if a & b:
                        continue
                    if x < y:
                        intervals.append((y, x, a, b))
                    shifts[y-x].setdefault(x, (a, b))
            family = []
            end = None
            for y, x, a, b in sorted(intervals):
                if end is None or x >= end:
                    family.append((a, b))
                    end = y
            if family:
                count['gap_families'] += 1
                count['terms'] += family_checks(values, k, family, True)
            for cell in shifts.values():
                count['shift_families'] += 1
                count['terms'] += family_checks(values, k, list(cell.values()), False)
    return count


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    record = dict(arithmetic=constants(), finite_examples=grid())
    certificate = Path(__file__).with_name('certificate.json')
    if certificate.exists():
        assert record == json.loads(certificate.read_text(encoding='utf-8'))
    print(json.dumps(record, indent=2))
