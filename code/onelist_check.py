"""One changed list of man 0 in the XOR profile: Theorem (one list) and its corollary.

n = 4: all 24 lists.  n = 8: all 40,320 lists (mode 'all') or a sample.
Checks: s <= I_n - (c + 0.45 (b - c)) D_n for every nonidentity list, where b is the number of
nonrecords and c the number of maximal runs of consecutive ranks among them; the maximum over
nonidentity lists is I_n - D_n, attained exactly by the n - 1 lists that move the first entry to a
later position; each of these has n^2 - 2 stable pairs; every nonidentity list leaves a pair missing.
"""
import sys, os, itertools, random
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sm import stable_matchings, xor_profile

I = {2: 2, 4: 10, 8: 268, 16: 195472}
D = {2: 1, 4: 2, 8: 20, 16: 5360}


def records(L):
    pos = {x: k for k, x in enumerate(L)}
    n = len(L)
    non = [x for x in range(n) if any(pos[y] < pos[x] for y in range(x + 1, n))]
    runs = sum(1 for x in non if x - 1 not in non)
    return len(non), runs


def run(n, lists):
    men, women = xor_profile(n)
    best, arg = 0, []
    count = 0
    for L in lists:
        L = list(L)
        if L == list(range(n)):
            continue
        m2 = [list(l) for l in men]
        m2[0] = L
        s, pairs, _ = stable_matchings(m2, women)
        b, c = records(L)
        assert b >= 1
        assert len(pairs) < n * n, L
        assert Fraction(s) <= I[n] - (c + Fraction(45, 100) * (b - c)) * D[n], (L, s, b, c)
        if s > best:
            best, arg = s, [L]
        elif s == best:
            arg.append(L)
        if s == I[n] - D[n]:
            assert len(pairs) == n * n - 2, (L, len(pairs))
        count += 1
    return count, best, arg


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
    cnt, best, arg = run(4, itertools.permutations(range(4)))
    print('n=4 lists', cnt, 'max', best, 'maximizers', arg)
    assert best == 8 and len(arg) == 3 and all(L[1:] != [] and L.index(0) > 0 for L in arg)
    if mode == 'all':
        lists = itertools.permutations(range(8))
    else:
        rng = random.Random(20261216)
        lists = [rng.sample(range(8), 8) for _ in range(3000)]
        lists += [[1, 2, 3, 4, 5, 6, 7][:k] + [0] + [1, 2, 3, 4, 5, 6, 7][k:] for k in range(1, 8)]
    cnt, best, arg = run(8, lists)
    print('n=8 lists', cnt, 'max', best, 'number of maximizers', len(arg))
    assert best == 248
    for L in arg:
        rest = [x for x in L if x != 0]
        assert rest == list(range(1, 8)) and L.index(0) > 0, L
    if mode == 'all':
        assert len(arg) == 7
    print('passed')
