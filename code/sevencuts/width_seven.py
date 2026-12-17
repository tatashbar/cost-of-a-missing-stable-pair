"""Arithmetic of the width-seven theorem at sixteen couples.

Uses the pair and triple caps U_m, V_m for histories of width at most seven on sixteen men
(sixteen/bounds/paircap.py and cross.py) and the seven numbers of stats (printed by refined.py).
"""
import sys, os
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'sixteen', 'bounds'))
import paircap, cross

assert __debug__, 'Enable assertions.'
D, R, A, x1, x2, x3, L = map(int, open(os.path.join(here, 'stats')).read().split())
assert (D, R, A, x1, x2, x3, L) == (999999491, -492041619157, 8932368241, 0, 23977084109, 0, 0)
target = 195472
W = 7
rows = {}
for m in range(7, 121):
    U, V = paircap.bound(W, m), cross.bound(W, m)
    base = 1 + m + U + V
    # D (a4+...+a7) <= A a3 + x2 a2' + R with a2' <= a2 <= U and a3 <= V
    rows[m] = (base + max(0, (A * V + x2 * U + R) // D), m, U, V)
top = max(rows.values())
below = max(rows[m] for m in rows if m <= 74)
print('width seven, all m (bound, m, U, V):', top)
print('width seven, m <= 74:', below)
assert top[0] == 377546 and top[1:] == (120, 3128, 30183)
assert below[0] == 194993 and below[1] == 74 and below[0] < target <= rows[75][0]

def ceil(a, b):
    return -((-a) // b)

# exactly 75 rotations: pairs in cuts and events in cuts
_, m, U, V = rows[75]
need = ceil(D * (target - 1 - m - U - V) - R - A * V, x2)

def balanced_pairs(e, k=7):
    q, r = divmod(e, k)
    parts = [q + 1] * r + [q] * (k - r)
    return (e * e - sum(p * p for p in parts)) // 2

events = next(e for e in range(200) if balanced_pairs(e) >= need)
print('m = 75: U, V =', U, V, ' pairs in cuts at least', need, ' events in cuts at least', events,
      ' (balanced pairs for', events - 1, 'events:', balanced_pairs(events - 1), ')')
assert (U, V) == (1703, 15797) and need == 1555 and events == 61 and balanced_pairs(60) == 1542
print('width-seven bounds verified: 377546 overall, 194993 with at most 74 rotations')
