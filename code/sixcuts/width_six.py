"""Arithmetic of the width-six theorem at sixteen couples.

Uses the pair and triple caps U_m, V_m for histories of width at most six on sixteen men
(sixteen/bounds/paircap.py and cross.py), the three numbers of main/stats (printed by refined.py)
and the certificate constants of main/credits.txt and main/eta.txt (checked by verify_sixcuts.cpp).
"""
import sys, os
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'sixteen', 'bounds'))
import paircap, cross

assert __debug__, 'Enable assertions.'
D, R, A = map(int, open(os.path.join(here, 'main', 'stats')).read().split())
assert (D, R, A) == (999999492, -50721829458, 7698564501)
A0 = int(open(os.path.join(here, 'main', 'credits.txt')).readline().split()[0])
eta = int(open(os.path.join(here, 'main', 'eta.txt')).read())
B, eps = 10**9, 500
Bstar, Astar = B - eps, A0 + eps
assert (Astar, eta) == (4672405032, 270676160)
target = 195472
W = 6
with_cut, without_cut = [], []
for m in range(121):
    U, V = paircap.bound(W, m), cross.bound(W, m)
    base = 1 + m + U + V
    # width exactly six (a cut exists, so m >= 6): D (a4+a5+a6) <= A a3 + R
    if m >= 6:
        with_cut.append((base + max(0, (A * V + R) // D), m, U, V))
    # width at most five (no cut): (B_* - eta)(a4+a5) <= A_* a3
    without_cut.append((base + (Astar * V) // (Bstar - eta), m, U, V))
six_all = max(with_cut)
six_95 = max(x for x in with_cut if x[1] <= 95)
five_all = max(without_cut)
five_95 = max(x for x in without_cut if x[1] <= 95)
print('width six, all m (bound, m, U, V):', six_all)
print('width six, m <= 95:', six_95)
print('width six, m = 96:', with_cut[96 - 6])
print('width at most five, all m:', five_all)
print('width at most five, m <= 95:', five_95)
assert six_all[0] == 262727 and six_all[1:] == (120, 3118, 29837)
assert six_95[0] == 194644 and six_95[1:] == (95, 2326, 22104)
assert six_95[0] < target <= with_cut[96 - 6][0]
assert five_all[0] <= six_all[0] and five_95[0] <= six_95[0]
print('width-six bounds verified: 262727 overall, 194644 with at most 95 rotations')
