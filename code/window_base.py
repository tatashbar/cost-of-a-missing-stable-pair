"""Integer base checks for arbitrary changes to one list."""
from collections import Counter
from functools import lru_cache
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unilateral import check, localized


def open_counts(n):
    # Man 0 never consumes the vacancy. The terminal woman can be
    # left at any index. Only ordinary active indices are stored.
    @lru_cache(None)
    def transitions(t, active, z):
        d = t ^ (t + 1)
        choices = [0]
        for i in range(1, n):
            j = i ^ d
            if i >= j or z in (i, j):
                continue
            if (active >> i) & (active >> j) & 1:
                choices += [v | (1 << i) | (1 << j) for v in choices]
        out = [(v, z ^ d) for v in choices]
        if (active >> (z ^ d)) & 1:
            out += [(v | (1 << (z ^ d)), z) for v in choices]
        return out

    states = Counter({((1 << n) - 2, 0, 0): 1})
    for t in range(n-1):
        nxt = Counter()
        for (active, z, a), count in states.items():
            for mask, y in transitions(t, active, z):
                nxt[mask, y, a or (t+1 if y else 0)] += count
        states = nxt
    by_move = Counter()
    low = 0
    for (mask, z, a), count in states.items():
        by_move[a] += count
        if z < n//2:
            low += count
    check(2*low == sum(by_move.values()), 'terminal symmetry')
    return by_move


def base():
    prev_delta, prev_d = [1], 1
    d = 1
    for n in (2, 4, 8, 16):
        normal, extra, _ = localized(n)
        standard = sum(normal.values())
        freq, gains = [Counter() for _ in range(2)]
        for values, output in ((normal, freq), (extra, gains)):
            for (a, q, v), count in values.items():
                output[a] += count
        moves = open_counts(n)
        check(moves[0] == d == min(freq.values()), 'endpoint or no move')
        total = sum(moves.values())
        moves[0] = 0
        delta = [freq[a] - gains[a] for a in range(n)]
        check(min(delta) > 0, 'nonpositive margin')
        check(all(100 * delta[a] >= 45 * d for a in range(1, n)), 'margin 0.45 D')
        print(f'n={n} I={standard} D={d} R={total}')
        print('frequencies', [freq[i] for i in range(n)])
        print('first blockers', [gains[i] for i in range(n)])
        print('first moves', [moves[i] for i in range(n)])
        if n == 16:
            for a in range(n):
                check(20*moves[a] <= 3*standard, 'r bound')
                check(20*standard*delta[a] >= d*(9*standard + 33*moves[a]), 'margin')
                check(10*delta[a]*prev_d >= 7*d*prev_delta[a % (n//2)], 'ratio')
        prev_delta, prev_d = delta, d
        d *= standard
    print('All integer base checks passed.')


if __name__ == '__main__':
    base()
