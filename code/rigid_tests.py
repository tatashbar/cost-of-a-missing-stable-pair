"""Check all the local leading-cell equality examples by direct enumeration.
The single command-line argument is the path to the compiled blocking.cpp.
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # lets python -I find the modules next to this file
from itertools import product
from cell_tests import profile, check


def targets():
    moves = [p for p in product(range(8), repeat=2) if p != (0, 0)]
    for i in range(0, 8, 2):
        for d in moves:
            yield 0, i, d, 248
    for i in range(8):
        for d in range(2, 8):
            yield 1, i, (d,), 238
    for i in (0, 4):
        for a, b in product(moves, repeat=2):
            yield 0, i, a+b, 238
        for d in product(range(2, 8), repeat=4):
            yield 1, i, d, 238


def example(n, r, i, d):
    p = profile(n)
    for j, t in enumerate(d):
        row = p[i+j]
        row.insert(t, row.pop(r))
    return p


def run(n, sample):
    profiles = [example(n, r, i, d) for r, i, d, v in sample]
    for (value, absent), (r, i, d, v) in zip(check(profiles), sample, strict=True):
        assert value == (v if n == 8 else 195472 - 268*(268-v))
        assert absent == {(x, x ^ r) for x in range(i, i+len(d))}
    print(n, 'profiles', len(profiles), 'counts and absent pairs verified')


if __name__ == '__main__':
    cases = list(targets())
    run(8, cases)
    run(16, cases[::487] + [cases[252], cases[300], cases[-1]])
