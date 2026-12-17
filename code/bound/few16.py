"""Corollary on few stable pairs at sixteen couples, from the weights of Section 13.

A profile on sixteen couples with m stable pairs has a history in which each person z has
d_z + 1 stable partners, so the degrees on each side sum to m - 16. By the criterion of Section 13,
the number of stable matchings is at most exp(F) with F = (1/2) * sum over all 32 people of W(d_z),
W(d) = h_1 + ... + h_d. Since h is nonincreasing, W is concave and the sum is largest for
balanced degrees. The program bounds exp(F) from both sides in exact rational arithmetic.
Python standard library only; run with assertions enabled.
"""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

lines = Path(__file__).with_name("weights.txt").read_text().splitlines()
h = [None] + [Q(int(l.split()[1]), 10**15) for l in lines if l.strip() and not l.startswith("#")]
assert all(h[i] >= h[i + 1] > 0 for i in range(1, len(h) - 1)), "weights must be positive and nonincreasing"


def W(d):
    return sum(h[1:d + 1], Q(0))


GRID = 10**40


def exp_bounds(x):
    """Rational lower and upper bounds for exp(x), 0 <= x < 64: Taylor series at x/64, then six squarings."""
    y = x / 64
    assert 0 <= y < 1
    p = sum(y**j / factorial(j) for j in range(31))
    rem = 3 * y**31 / factorial(31)  # exp(y) - p <= y^31/31! * exp(y) < 3 y^31/31!
    lo = Q((p.numerator * GRID) // p.denominator, GRID)
    up = p + rem
    hi = Q(-((-up.numerator * GRID) // up.denominator), GRID)
    for _ in range(6):
        lo = lo * lo
        lo = Q((lo.numerator * GRID) // lo.denominator, GRID)
        hi = hi * hi
        hi = Q(-((-hi.numerator * GRID) // hi.denominator), GRID)
    return lo, hi


def bound(m):
    s = m - 16
    a, r = divmod(s, 16)
    assert a + 1 <= 15
    F = (16 - r) * W(a) + r * W(a + 1)  # half of the sum over both sides
    lo, hi = exp_bounds(F)
    assert lo <= hi and int(lo) == int(hi), m
    return int(hi)


I16 = 195472
values = {m: bound(m) for m in range(16, 176)}
for m in (120, 123, 130, 140, 150, 155, 158, 159, 160, 161):
    print("stable pairs", m, "bound", values[m])
assert all(values[m] <= values[m + 1] for m in range(16, 175))
assert values[123] == 101829 and values[159] == 195116 and values[160] == 198130
best = max(m for m in values if values[m] < I16)
assert best == 159
print("at most", best, "stable pairs: at most", values[best], "stable matchings, below I_16 =", I16)
best2 = max(m for m in values if values[m] < 190112)
assert best2 == 157 and values[157] == 189225
print("at most", best2, "stable pairs: at most", values[best2], "stable matchings, below I_16 - D_16 = 190112")
