"""XOR counts I_n, D_n, frequencies nu_n(q), the witness I_n - D_n with two missing pairs, n = 2..16."""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sm import stable_matchings, xor_profile

I = {1: 1, 2: 2}
m = 2
while m < 32:
    I[2 * m] = 3 * I[m] ** 2 - 2 * I[m // 2] ** 4
    m *= 2
D = {1: 1}
m = 1
while m < 32:
    D[2 * m] = I[m] * D[m]
    m *= 2
print('I', I)
print('D', D)

for n in (2, 4, 8, 16):
    t0 = time.time()
    men, women = xor_profile(n)
    c, pairs, mats = stable_matchings(men, women, keep=True)
    nu = [sum(1 for p in mats if p[0] == q) for q in range(n)]  # man 0's rank q = partner q
    assert c == I[n], (n, c)
    assert nu[0] == nu[-1] == D[n]
    assert all(2 * x >= 3 * D[n] for x in nu[1:-1])
    assert len(pairs) == n * n
    # witness: women 0 and 1 move their first choice to the bottom
    w2 = [list(l) for l in women]
    for j in (0, 1):
        w2[j] = w2[j][1:] + w2[j][:1]
    c2, pairs2, mats2 = stable_matchings(men, w2, keep=True)
    missing = sorted(set((i, j) for i in range(n) for j in range(n)) - pairs2)
    assert c2 == I[n] - D[n], (n, c2)
    assert missing == [(n - 2, 1), (n - 1, 0)], missing
    assert set(mats2) == set(p for p in mats if p[n - 2] != 1)
    print(f'n={n}: I={c} D={D[n]} nu={nu} witness={c2} missing={missing}')
print('all XOR checks passed')
