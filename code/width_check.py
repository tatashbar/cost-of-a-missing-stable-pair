"""Exact arithmetic for the width corollary.

J <= (12/11)^(4n-2) * (1121^2/4608)^(w/2) with w <= n/6 must be below L_n = I_n - D_n.
Checks: (12/11)^4 (1121^2/4608)^(1/12) < L_128^(1/128) (raised to the power 384),
(12/11)^4 (1121^2/4608)^(5/64) < L_32^(1/32) (raised to the power 64*... ), and L_n >= L_m^(n/m).
Also the small orders 4, 8, 16, and the constant F^2 = 1121^2/4608 for z = 1/11.
"""
from fractions import Fraction as Fr

I = {1: 1, 2: 2}
m = 2
while m < 256:
    I[2 * m] = 3 * I[m] ** 2 - 2 * I[m // 2] ** 4
    m *= 2
D = {1: 1}
m = 1
while m < 256:
    D[2 * m] = I[m] * D[m]
    m *= 2
L = {n: I[n] - D[n] for n in I if n >= 2}

z = Fr(1, 11)
lam = Fr(8, 9)
R = Fr(9, 32) / z ** 2
F2 = lam * (1 + R) ** 2 / 4
assert F2 == Fr(1121 ** 2, 4608), F2
c = Fr(12, 11)
# n >= 128: (c^4 * F2^(1/12))^384 < L_128^3   <=>  c^1536 * F2^32 < L_128^3
assert c ** 1536 * F2 ** 32 < L[128] ** 3
# n = 32, 64 with w/n <= 5/32: (c^4 * F2^(5/64))^64 < L_32^2  <=> c^256 F2^5 < L_32^2
assert c ** 256 * F2 ** 5 < L[32] ** 2
assert L[32] == 103262804480
# L_n >= L_m^(n/m) for the values used
for n in (32, 64, 128, 256):
    assert L[n] >= L[32] ** (n // 32)
for n in (128, 256):
    assert L[n] >= L[128] ** (n // 128)
# the inequality (12/11)^(4n-2) F2^(w/2) < L_n for w <= n/6 then follows; spot check exactly
for n in (32, 64, 128, 256):
    w = n // 6
    lhs = c ** (4 * n - 2) * F2 ** w  # squared form: compare lhs^... use F2^(w/2) squared
    assert (c ** (4 * n - 2)) ** 2 * F2 ** w < L[n] ** 2, n
# small orders
assert 61 ** 2 < L[16] and 29 < L[8] and 1 < L[4]
print('L_n:', {n: L[n] for n in (4, 8, 16, 32)})
print('width corollary arithmetic passed')
