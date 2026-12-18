"""Assembly of the bound at sixteen couples with the term for antichains of eight events.

Evaluates the function cut(z) of the proposition on full cuts exactly as defined in the paper
(z <= 55 gates), reads the constants A, B, L of the five certificates w700.txt, ..., w2400.txt
(checked by verify_density.cpp), the general certificates w1112.txt (verify_general.cpp),
w1722.txt (verify_exact.cpp) and w21.txt (verify_phi.cpp, version 1.7) and,
at 120 events, where every event is a swap, the swap certificate w1631.txt (verify_swaps.cpp);
the pair and triple caps U_m, V_m for width eight (sixteen/bounds/paircap.py and cross.py),
replaced for 117 <= m <= 120 by the caps for complete histories (sixteen/complete/check.py at 117 and 118,
sixteen/rooted/check.py at 119 and 120 for U, sixteen/windows/check.py for V, lowered in version 1.7
by the triple caps of sixteen/triples/verify.py);
and evaluates the bound for every number m of events.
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
extra = {}
for label, dim0, edge0 in ((1112, 5, 6), (1631, 5, 0), (1722, 5, 0), (21, 5, 0)):
    head = list(map(int, open(os.path.join(here, 'w%d.txt' % label)).readline().split()))
    n, w, dim, A, B, L, edge = head[:7]
    assert (n, w, dim, B, edge) == (16, 8, dim0, 10**7, edge0) and A > 0 and L > 0
    extra[label] = (label, A, B, L)
assert extra[1112] == (1112, 127269807, 10**7, 264443202)
assert extra[1631] == (1631, 126407672, 10**7, 269678734)
assert extra[1722] == (1722, 127746416, 10**7, 250281882)
assert extra[21] == (21, 127102368, 10**7, 244971557)
COMPLETE16 = {117: (3038, 29098), 118: (3057, 29251), 119: (3076, 29301), 120: (3084, 29267)}
TRIPLES21 = {117: 28911, 118: 29036, 119: 29114, 120: 28994}   # sixteen/triples/verify.py
COMPLETE = {m: (u, min(v, TRIPLES21[m])) for m, (u, v) in COMPLETE16.items()}
assert COMPLETE == {117: (3038, 28911), 118: (3057, 29036), 119: (3076, 29114), 120: (3084, 28994)}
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


def caps(m):
    if m in COMPLETE:
        return COMPLETE[m]
    return paircap.bound(8, m), cross.bound(8, m)


def certificates(m):
    """The swap certificate applies at m = 120: sixteen men make at most 240 changes of partner."""
    return tables + [extra[1112], extra[1722], extra[21]] + ([extra[1631]] if m == 120 else [])


rows = {}
for m in range(121):
    U, V = caps(m)
    base = 1 + m + U + V
    a8 = cut[min((m - 8) // 2, 55)] if m >= 8 else 0     # a_8 = 0 below width eight; z <= 55 here
    best = min((base + (A * V + L * a8) // B, label) for label, A, B, L in certificates(m))
    rows[m] = (best[0], m, U, V, a8, best[1])
top = max(rows.values())
print('all histories with at most 55 gates (bound, m, U, V, cut, table):', top)
for m in range(117, 121):
    print('  m =', m, rows[m])
# the display of the paper, in exact integer arithmetic
assert rows[119][2:6] == (3076, 29114, 1753, 21)
x = 1 + 119 + 3076 + 29114
y = (127102368 * 29114 + 244971557 * 1753) // 10**7
assert (x, y, x + y) == (32310, 412989, 445299) and rows[119][0] == 445299
print('m = 119:', x, '+', y, '=', x + y)
assert [rows[m][0] for m in (117, 118, 120)] == [441643, 444209, 443663]
assert max(rows[m] for m in rows if m <= 116)[:2] == (443968, 116)
TOP = 445299
assert top[0] == TOP and COVERED < TOP
below = max(rows[m] for m in rows if m <= 64)
print('width eight, m <= 64:', below)
assert below[:4] == (191003, 64, 1357, 12275) and below[0] < target

# width eight with exactly 65 events: every certificate must allow at least the target
_, m, U, V, _, _ = rows[65]
need = max(ceil(B * (target - 1 - m - U - V) - A * V, L) for label, A, B, L in certificates(65))
gates = next(z for z in range(56) if cut[z] >= need)
print('m = 65: U, V =', U, V, ' full cuts needed', need, ' gates at least', gates,
      ' events in full cuts at least', 8 + 2 * gates)
assert (U, V) == (1389, 12602) and need == 868 and gates == 28 and 8 + 2 * gates == 64
print('bound at sixteen couples verified: 445299; width eight needs at least 65 events')
