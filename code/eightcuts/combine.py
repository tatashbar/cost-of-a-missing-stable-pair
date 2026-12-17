"""Assembly of the bound at sixteen couples with the term for antichains of eight events.

Evaluates the function cut(z) of the proposition on full cuts exactly as defined in the paper,
reads the constants A, B, L of the certificate w8.txt (checked by verify_eightcuts.cpp) and the
pair and triple caps U_m, V_m for width eight (sixteen/bounds/paircap.py and cross.py), and
evaluates the bound for every number m of events.
"""
import sys, os
from itertools import combinations_with_replacement as tuples, product
from math import comb, prod
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'sixteen', 'bounds'))
import paircap, cross

assert __debug__, 'Enable assertions.'
target = 195472
n, w, dim, A, B, L = map(int, open(os.path.join(here, 'w8.txt')).readline().split())
assert (n, w, dim, A, B, L) == (16, 8, 3, 136396049, 10**7, 207180863)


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


Ls = [short(j) for j in range(57)]


def first(z):
    p = min(10 * z, comb(z, 2) - sum(max(0, z - Ls[j]) for j in range(1, z)))
    return 1 + z + 3 * p + min(p, q(z))


def H(z):
    if z <= 53:
        return 1 + z + 30 * z + q(z)
    if z == 54:
        return max(1 + 54 + 3 * 513 + q(54), 1 + 54 + 3 * 540 + q(53))
    if z == 55:
        return max(1 + 55 + 3 * 531 + q(55), 1 + 55 + 3 * 514 + q(54))
    assert z == 56
    return 1 + 56 + 3 * 533 + q(56)


# all-binary bound P <= 10z - 27 for z >= 3 (proved by hand; the recursion of its proof is replayed)
binary = [0, 0, 1, 3]
for z in range(4, 57):
    binary.append(max(10 * (z - 3) + 3, binary[z - 1], 1 + binary[z - 2]))
    assert binary[z] <= 10 * z - 27

cut = []
for z in range(57):
    cut.append(max(min(first(y), H(y)) for y in range(z + 1)))
assert cut == sorted(cut)
assert (cut[23], cut[27], cut[28], cut[56]) == (687, 897, 954, 2073)
print('cut(z) for z = 0..56:', cut)


def ceil(a, b):
    return -((-a) // b)


rows = {}
for m in range(121):
    U, V = paircap.bound(8, m), cross.bound(8, m)
    base = 1 + m + U + V
    a8 = cut[(m - 8) // 2] if m >= 8 else 0     # a_8 = 0 below width eight
    rows[m] = (base + (A * V + L * a8) // B, m, U, V, a8)
top = max(rows.values())
print('all histories (bound, m, U, V, cut):', top)
assert top == (489284, 120, 3133, 30266, 2073)
below = max(rows[m] for m in rows if m <= 63)
print('width eight, m <= 63:', below)
assert below[0] == 194901 and below[1] == 63 and below[2:4] == (1325, 11949)

# width eight with exactly 64 events
_, m, U, V, _ = rows[64]
need = ceil(B * (target - 1 - m - U - V) - A * V, L)
gates = next(z for z in range(57) if cut[z] >= need)
print('m = 64: U, V =', U, V, ' full cuts needed', need, ' gates at least', gates,
      ' events in full cuts at least', 8 + 2 * gates)
assert (U, V) == (1357, 12275) and need == 693 and gates == 24 and 8 + 2 * gates == 56
_, m, U, V, _ = rows[63]
print('m = 63: full cuts needed', ceil(B * (target - 1 - m - U - V) - A * V, L))
print('bound at sixteen couples verified: 489284; width eight needs at least 64 events')
