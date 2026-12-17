"""Assembly of the bound at sixteen couples with the term for antichains of eight events.

Evaluates the function cut(z) of the proposition on full cuts exactly as defined in the paper
(z <= 55 gates), reads the constants A, B, L of the five certificates w700.txt, ..., w2400.txt
(checked by verify_density.cpp) and the pair and triple caps U_m, V_m for width eight
(sixteen/bounds/paircap.py and cross.py), and evaluates the bound for every number m of events.
For 56 gates the bound 203,329 of the theorem on histories covered by full cuts is used
(covered/check.py).
"""
import sys, os
from itertools import combinations_with_replacement as tuples, product
from math import comb, prod
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'sixteen', 'bounds'))
import paircap, cross

assert __debug__, 'Enable assertions.'
target = 195472
tables = []
for label in (700, 1500, 1790, 2100, 2400):
    n, w, dim, A, B, L, edge, lam = map(int, open(os.path.join(here, 'w%d.txt' % label)).readline().split())
    assert (n, w, dim, B, edge) == (16, 8, 4, 10**7, 6) and A > 0 and L > 0 and lam >= 0
    tables.append((label, A, B, L))
assert tables[2] == (1790, 132409558, 10**7, 245174490)
COVERED = 203329    # J(P) for z = 56 (every event in a full cut, every gate binary)


def short(j):
    """L_j: gates with an inclusive past of at most j gates in an order-convex set of gates."""
    best = 0
    for l in range(1, 5):
        for r in tuples(range(2, 9), l):
            if sum(r) > 8:
                continue
            a = [min(j, s * (s - 1) - (s == 3)) for s in r]
            b = [j - x for x in a]
            best = max(best, sum(a) + min(sum(b) // 2, sum(b) - max(b)))
    return best


def q(h):
    """Bound for the weight of frames (antichains of four gates)."""
    if h < 4:
        return 0
    for d in (2, 3, 4):
        for wts in product((1, 2), repeat=d):
            assert (8 if d == 2 else 2 ** (4 - d)) * prod(wts) <= 8 * sum(wts)
    for wts in product((1, 2), repeat=4):
        assert prod(wts) + 8 * (h - sum(wts)) <= 1 + 8 * (h - 4)
    return 1 + 8 * (h - 4)


Ls = [short(j) for j in range(56)]


def first(z):
    p = min(10 * z, comb(z, 2) - sum(max(0, z - Ls[j]) for j in range(1, z)))
    return 1 + z + 3 * p + min(p, q(z))


def siblings(z):
    """Proposition on sibling blocks (arithmetic checked in bound.py)."""
    return max(1 + 31 * z, 1 + 34 * z - 118)


cut = []
for z in range(56):
    cut.append(max(min(first(y), siblings(y)) for y in range(z + 1)))
assert cut == sorted(cut)
assert (cut[23], cut[25], cut[26], cut[27], cut[28], cut[55]) == (687, 776, 807, 838, 869, 1753)
print('cut(z) for z = 0..55:', cut)


def ceil(a, b):
    return -((-a) // b)


rows = {}
for m in range(121):
    U, V = paircap.bound(8, m), cross.bound(8, m)
    base = 1 + m + U + V
    a8 = cut[min((m - 8) // 2, 55)] if m >= 8 else 0     # a_8 = 0 below width eight; z <= 55 here
    best = min((base + (A * V + L * a8) // B, label) for label, A, B, L in tables)
    rows[m] = (best[0], m, U, V, a8, best[1])
top = max(rows.values())
print('all histories with at most 55 gates (bound, m, U, V, cut, table):', top)
assert top == (476139, 120, 3133, 30188, 1753, 1790)
assert COVERED < top[0]
below = max(rows[m] for m in rows if m <= 63)
print('width eight, m <= 63:', below)
assert below[0] == 191956 and below[1] == 63 and below[2:4] == (1325, 11949)

# width eight with exactly 64 events: every table must allow at least the target
_, m, U, V, _, _ = rows[64]
need = max(ceil(B * (target - 1 - m - U - V) - A * V, L) for label, A, B, L in tables)
gates = next(z for z in range(56) if cut[z] >= need)
print('m = 64: U, V =', U, V, ' full cuts needed', need, ' gates at least', gates,
      ' events in full cuts at least', 8 + 2 * gates)
assert (U, V) == (1357, 12275) and need == 785 and gates == 26 and 8 + 2 * gates == 60
print('bound at sixteen couples verified: 476139; width eight needs at least 64 events')
