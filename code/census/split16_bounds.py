"""Two finite checks for split histories on sixteen men.

Usage: python3 -I split16_bounds.py profiles.txt

(1) Deletion next to the transfer. For each of the six histories with 268 ideals (the first six profiles of the
catalogue), in both directions of time, and each swap e of its last round, let H be the history without e. The
program computes the boundary counts f_H(T), the number of ideals of H that contain every event of every man of T,
checks f_H(empty set) = 248, and computes over all 315 ordinary trees Z on the eight men
    Z(H, Z) = sum over nonempty proper T of f_H(T)^2 F_Z([8] - T)^2,
where F_Z(T) (T nonempty) is the product over the two quartets of Z of 10 if the quartet misses T and otherwise of 2
for every pair of the quartet that misses T. It prints the largest value, which must be below 51,824.

(2) Antichains through one crossing swap. For four ordinary trees with the common top split {0,1,2,3}, {4,5,6,7}
(3 pairings on each quartet, 9^4 choices) it computes, with F(empty set) = 268,
    L = sum over T of F_A(T) F_B(T) F_C([8] - T) F_D([8] - T),
and for every crossing index u
    N_u = sum over T contained in [8] - {u} of F_A(T + u) F_B(T + u) F_C([8] - T) F_D([8] - T),
the number of antichains through the crossing swap u when the four parts have these boundary counts. It checks that
N_u = 5,360 for every u when the four trees coincide, and that N_u >= L - 190,112 for every u whenever L > 190,112.
"""
import sys
from itertools import combinations
assert __debug__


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


def boundary(events):
    last = [0] * 8
    pre = []
    for k, e in enumerate(events):
        z = 1 << k
        for u in e:
            z |= last[u]
        pre.append(z)
        for u in e:
            last[u] = z
    memo = {}

    def cnt(s):
        if not s:
            return 1
        v = memo.get(s)
        if v is None:
            x = s.bit_length() - 1
            v = cnt(s ^ (1 << x)) + cnt(s & ~pre[x])
            memo[s] = v
        return v
    full = (1 << len(events)) - 1
    f = []
    for T in range(256):
        R = 0
        for k, e in enumerate(events):
            if any(T >> u & 1 for u in e):
                R |= pre[k]
        f.append(cnt(full & ~R))
    return f


def tree_table(quartets, pairs, empty=0):
    F = [0] * 256
    F[0] = empty
    for T in range(1, 256):
        v = 1
        for G in quartets:
            if not any(T >> x & 1 for x in G):
                v *= 10
            else:
                for a, b in pairs:
                    if a in G and not (T >> a & 1) and not (T >> b & 1):
                        v *= 2
        F[T] = v
    return F


def all_trees():
    out = []
    for Q in combinations(range(8), 4):
        if 0 not in Q:
            continue
        R = tuple(x for x in range(8) if x not in Q)
        for p in ((Q[0], Q[1]), (Q[0], Q[2]), (Q[0], Q[3])):
            for q in ((R[0], R[1]), (R[0], R[2]), (R[0], R[3])):
                pairs = [p, tuple(x for x in Q if x not in p), q, tuple(x for x in R if x not in q)]
                out.append(tree_table((Q, R), pairs))
    assert len(out) == 315
    return out


# (1) deletion of a swap of the round next to the transfer
TABLES = all_trees()
largest = 0
cases = 0
for pid, c, ml in blocks(sys.argv[1]):
    if pid > 6:
        break
    assert c == 268
    L = rounds(ml)
    for R in (L, L[::-1]):
        for e in R[-1]:
            ev = [x for S in R[:-1] for x in S] + [x for x in R[-1] if x != e]
            f = boundary(ev)
            assert f[0] == 248
            z = max(sum(f[T] ** 2 * F[255 ^ T] ** 2 for T in range(1, 255)) for F in TABLES)
            largest = max(largest, z)
            cases += 1
print('deletions next to the transfer:', cases, 'histories, largest Z(H, Z) over all trees', largest)
assert largest < 51824
print('bound: 248*268 + 268^2 + (%d + 51824)/2 = %s < 190112' % (largest, 248 * 268 + 268 ** 2 + (largest + 51824) / 2))

# (2) antichains through one crossing swap
Q0, Q1 = (0, 1, 2, 3), (4, 5, 6, 7)


def pairings(Q):
    a = Q[0]
    return [[(a, b), tuple(x for x in Q if x not in (a, b))] for b in Q[1:]]


TREES = [tree_table((Q0, Q1), p + q, 268) for p in pairings(Q0) for q in pairings(Q1)]
assert len(TREES) == 9
FULL = 255
over = 0
values = {}
for A in range(9):
    for B in range(9):
        for C in range(9):
            for D in range(9):
                FA, FB, FC, FD = TREES[A], TREES[B], TREES[C], TREES[D]
                Lval = sum(FA[T] * FB[T] * FC[FULL ^ T] * FD[FULL ^ T] for T in range(256))
                N = []
                for u in range(8):
                    rest = FULL ^ (1 << u)
                    s = 0
                    T = rest
                    while True:
                        s += FA[T | 1 << u] * FB[T | 1 << u] * FC[FULL ^ T] * FD[FULL ^ T]
                        if T == 0:
                            break
                        T = (T - 1) & rest
                    N.append(s)
                if A == B == C == D:
                    assert Lval == 195472 and N == [5360] * 8
                if Lval > 190112:
                    over += 1
                    assert min(N) >= Lval - 190112
                    key = (Lval, min(N))
                    values[key] = values.get(key, 0) + 1
print('four trees with a common top split: %d of 6561 choices have L > 190112' % over)
for (Lval, n), k in sorted(values.items(), reverse=True):
    print('L', Lval, 'smallest N_u', n, 'L - 190112', Lval - 190112, 'choices', k)
print('N_u = 5360 for coinciding trees and N_u >= L - 190112 whenever L > 190112')
