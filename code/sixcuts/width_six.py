"""Arithmetic of the width-six theorem at sixteen couples.

Uses the pair and triple caps U_m, V_m for histories of width at most six on sixteen men
(sixteen/bounds/paircap.py and cross.py) and the constants of the main table of the cut
certificate (main/stats, checked by verify_sixcuts.cpp and refined.py).
"""
import sys, os
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'sixteen', 'bounds'))
import paircap, cross

D, R, Ae, l1, l2, l3, L = map(int, open(os.path.join(here, 'main', 'stats')).read().split())
assert (l1, l2, L) == (0, 0, 0) and R < 0
B, eps = 10**9, 500
W = 6
with_cut, without_cut = [], []
for m in range(121):
    U, V = paircap.bound(W, m), cross.bound(W, m)
    base = 1 + m + U + V
    # width exactly six (a cut exists, so m >= 6): D (v4+v5+v6) <= R + (A+eps+lambda_3) V, using y_3 <= V
    if m >= 6:
        with_cut.append((base + max(0, ((Ae + l3) * V + R) // D), m, U, V))
    # width at most five (no cut): (B-eps)(v4+v5) <= (A+eps) V
    without_cut.append((base + (Ae * V) // (B - eps), m, U, V))
print('width six, all m:', max(with_cut))
print('width six, m <= 94:', max(x for x in with_cut if x[1] <= 94))
print('width at most five, all m:', max(without_cut))
print('width at most five, m <= 94:', max(x for x in without_cut if x[1] <= 94))
assert max(with_cut)[0] == 268205 and max(x for x in with_cut if x[1] <= 94)[0] == 195341
assert max(without_cut)[0] <= 268205 and max(x for x in without_cut if x[1] <= 94)[0] <= 195341
print('width-six bounds verified: 268205 overall, 195341 with at most 94 rotations')
