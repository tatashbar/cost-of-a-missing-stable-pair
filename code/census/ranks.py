"""The rank test for the deletion of an end swap of an aligned history (Proposition on completions).

Usage: python3 -I ranks.py profiles.txt
For a history on n men whose last swap {a, b} is deleted, let s(h) (0 <= h <= n-2) be the least number of changes
of the woman Y that b holds at the end in any ideal containing the first h changes of a, computed from the down-set
of the h-th event of a. The program checks s(h) = s_n(h) with s_n(h) = 0 for h < n/2, n/4 for n/2 <= h < 3n/4 and
n/2 + s_{n/2}(h - n/2) otherwise, that the sum of the s(h) is (n/2 - 1)^2, and that the number of pairs (h, w) of
rank positions with h = n-1 or w >= n-1-s(h) is n + n^2/4; the same for the man b and the woman held by a.
It does so for all 48 choices of a swap of the first or the last round in the six histories with 268 ideals (the
first six profiles of the catalogue; first-round deletions through the history with the roles of men and women
exchanged and time reversed), and for the Irving-Leather history and its exchanged reversal for n = 4, ..., 128.
Output: the number of checked deletions and, for each n, n + n^2/4 and (n + n^2/4)^2 - 1.
"""
import sys
assert __debug__


def forced(n, h):
    m = n // 2
    if h < m:
        return 0
    if h < m + m // 2:
        return m // 2
    return m + forced(m, h - m)


def test(layers):
    n = 2 * len(layers[0])
    a, b = layers[-1][0]
    p = list(range(n))
    down = []
    men = [[] for _ in p]
    women = [[] for _ in p]
    for L in layers[:-1]:
        for i, j in L:
            v = 1 << len(down)
            for x in (i, j):
                if men[x]:
                    v |= down[men[x][-1]]
                men[x].append(len(down))
                women[p[x]].append(len(down))
            down.append(v)
            p[i], p[j] = p[j], p[i]
    for i, j in ((a, b), (b, a)):
        Y = p[j]
        S = [0] + [sum((down[x] >> y) & 1 for y in women[Y]) for x in men[i]]
        assert S == [forced(n, h) for h in range(n - 1)]
        assert sum(S) == (n // 2 - 1) ** 2
        assert sum(1 for h in range(n - 1) for w in range(n) if w >= n - 1 - S[h]) + n == n + n * n // 4


def dual(layers):
    # women as lines, time reversed
    p = list(range(2 * len(layers[0])))
    v = []
    for L in layers:
        v.append([(p[i], p[j]) for i, j in L])
        for i, j in L:
            p[i], p[j] = p[j], p[i]
    return v[::-1]


def blocks(path):
    a = list(map(int, open(path).read().split()))
    i = 0
    while i < len(a):
        pid, c = a[i], a[i + 1]
        i += 2
        ml = [a[i + 8 * r:i + 8 * r + 8] for r in range(8)]
        i += 128
        yield pid, c, ml


def rounds(ml):
    M = [[ml[i][t] for i in range(8)] for t in range(8)]
    ren = {M[0][i]: i for i in range(8)}
    M = [[ren[w] for w in row] for row in M]
    out = []
    for t in range(1, 8):
        inv = {M[t - 1][x]: x for x in range(8)}
        L = set()
        for i in range(8):
            j = inv[M[t][i]]
            assert j != i and inv[M[t][j]] == i
            L.add((min(i, j), max(i, j)))
        assert len(L) == 4
        out.append(sorted(L))
    return out


checked = 0
for pid, c, ml in blocks(sys.argv[1]):
    if pid > 6:
        break
    assert c == 268
    H = rounds(ml)
    for v in (H, dual(H)):
        for q in range(4):
            test(v[:-1] + [v[-1][q:] + v[-1][:q]])
            checked += 1
print('end-swap deletions of the six histories with 268 ideals:', checked)
for k in range(2, 8):
    n = 2 ** k
    layers = [[(i, j) for i in range(n) if i < (j := i ^ t ^ (t - 1))] for t in range(1, n)]
    test(layers)
    test(dual(layers))
    v = n + n * n // 4
    print(n, v, v * v - 1)
