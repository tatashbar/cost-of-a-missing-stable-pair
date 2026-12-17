"""Orbits of the histories on eight men with 248 ideals that come from the histories with 268 ideals.

Usage: python3 -I orbits8.py profiles.txt
The six classes with 268 stable matchings are the first six profiles of the catalogue. For each, the history is
read off the men's lists (column t is the assignment after t rounds, women renamed so that the initial assignment
is the identity). The program forms (a) the deletions of one swap of round 1 or of round 7 and (b) the fusions in
round 2, 4 or 6: two swaps a, b of the previous round whose men carry exactly two swaps of this round are replaced
by an alternating four-cycle (a0, x, a1, y) with {x, y} = b, in both orientations. For every history it checks that
no man receives a woman twice and counts the ideals (268, 248, 248). Two histories are identified if a common
relabeling of men and women (keeping the initial assignment the identity) maps one to the other, cycles being
compared up to rotation; the orbit of a history then has 8!/s members, s the order of its stabilizer.
Output: for each kind the number of orbits and of normalized histories.
"""
import sys
from itertools import permutations, combinations
from math import factorial
assert __debug__


def blocks(path):
    a = list(map(int, open(path).read().split()))
    i = 0
    while i < len(a):
        pid, c = a[i], a[i + 1]
        i += 2
        ml = [a[i + 8 * r:i + 8 * r + 8] for r in range(8)]
        i += 64
        i += 64
        yield pid, c, ml


def rounds(ml):
    M = [[ml[i][t] for i in range(8)] for t in range(8)]
    ren = {M[0][i]: i for i in range(8)}
    M = [[ren[w] for w in row] for row in M]
    H = []
    for t in range(1, 8):
        inv = {M[t - 1][x]: x for x in range(8)}
        L = set()
        for i in range(8):
            j = inv[M[t][i]]
            assert j != i and inv[M[t][j]] == i
            L.add((min(i, j), max(i, j)))
        assert len(L) == 4
        H.append(tuple(sorted(L)))
    return tuple(H)


def normalized(c):
    i = c.index(min(c))
    return c[i:] + c[:i]


PERMS = list(permutations(range(8)))


def form(H, p):
    return tuple(tuple(sorted(normalized(tuple(p[j] for j in c)) for c in L)) for L in H)


def verify(H, J):
    tokens = list(range(8))
    visits = [{i} for i in range(8)]
    events = []
    for L in H:
        used = set()
        old = tokens.copy()
        for c in L:
            assert len(c) == len(set(c)) and not used.intersection(c)
            used.update(c)
            for i, j in zip(c, c[1:] + c[:1]):
                assert old[j] not in visits[i]
                visits[i].add(old[j])
                tokens[i] = old[j]
            events.append(sum(1 << i for i in c))
    pre = []
    last = [0] * 8
    for k, e in enumerate(events):
        z = 1 << k
        for i in range(8):
            if e >> i & 1:
                z |= last[i]
        pre.append(z)
        for i in range(8):
            if e >> i & 1:
                last[i] = z
    memo = {}

    def count(s):
        if not s:
            return 1
        if s in memo:
            return memo[s]
        x = s.bit_length() - 1
        v = count(s ^ (1 << x)) + count(s & ~pre[x])
        memo[s] = v
        return v
    assert count((1 << len(events)) - 1) == J


reps = {}


def record(H, J, kind):
    verify(H, J)
    best = None
    s = 0
    for p in PERMS:
        f = form(H, p)
        if best is None or f < best:
            best, s = f, 1
        elif f == best:
            s += 1
    if best in reps:
        assert reps[best][0] == kind
    reps[best] = (kind, factorial(8) // s)


tops = [rounds(ml) for pid, c, ml in blocks(sys.argv[1]) if pid <= 6 and c == 268]
assert len(tops) == 6
for H in tops:
    record(H, 268, 'top')
    for k in (0, 6):
        for e in H[k]:
            L = tuple(x for x in H[k] if x != e)
            record(H[:k] + (L,) + H[k + 1:], 248, 'deletion ' + str(k + 1))
    for k in (1, 3, 5):
        for a, b in combinations(H[k - 1], 2):
            s = set(a + b)
            L = tuple(c for c in H[k] if not s.intersection(c))
            if len(L) != 2:
                continue
            for x, y in permutations(b):
                Q = L + ((a[0], x, a[1], y),)
                record(H[:k] + (Q,) + H[k + 1:], 248, 'fusion ' + str(k + 1))
for kind in sorted({k for k, n in reps.values()}):
    W = [n for k, n in reps.values() if k == kind]
    print(kind, 'orbits', len(W), 'normalized', sum(W))
