"""Small reproducible experiment. Scores here are only for ranking candidates.

Run with python3 -B highblocks/search.py. This does not certify global
optimality, or enter the proof in highblocks.tex. The exact verification
of the selected block is check.py.
"""
from itertools import product
from check import transitions


def estimate(matrix, k):
    # This floating-point iteration is a heuristic score only.
    p = [1.] * len(matrix)
    for _ in range(60):
        q = [sum(x*y for x, y in zip(row, p)) for row in matrix]
        f = max(q)
        if not f:
            return 0.
        p = [x/f for x in q]
    return f**(1/k)


def examples(k):
    t = 2**(k-2)
    w = (1, 2) + tuple(3*2**i for i in range(k-2))
    # Reverse the first two secondary magnitudes. Vary all higher signs.
    for signs in product((1, -1), repeat=k-2):
        z = (2, 1) + tuple(sign * 2**i for i, sign in enumerate(signs, 2))
        states, M = transitions(w, z, 3*t, t)
        yield estimate(M, k), w, z, 3*t, t, len(states)


if __name__ == '__main__':
    for k in range(3, 9):
        print(max(examples(k)))
