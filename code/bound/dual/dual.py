"""Rational lower bound for the fixed numerical search, independent of the upper bound."""
from fractions import Fraction as Q
from math import factorial
from ast import literal_eval
from hashlib import sha256
from pathlib import Path
if not __debug__:
    raise RuntimeError('Enable assertions.')
root = Path(__file__).resolve().parent
N, D, K = (196, 39, 9)
M = 4 * N
eps, d2, top, single, e3, dbl = map(Q, ('.117', '.13', '.01575', '.133', '.120', '.20265'))
C = Q('1.418')
rk = 5
hi2 = Q('.1445')
k = [0] + list(map(int, (root / 'breaks.txt').read_text().split()))
assert len(k) == N + 1
weights = {}
for line in (root / 'dual.txt').read_text().splitlines():
    label, weight = line.rsplit(' ', 1)
    tag = literal_eval(label)
    assert tag not in weights and isinstance(tag, tuple)
    weights[tag] = Q(int(weight), 10 ** 18)
    if tag[0] != 'eq':
        assert weights[tag] >= 0
wanted = set(weights)
targets = {tag: Q(w, 10 ** 14) for tag, w in ((literal_eval(k), int(w)) for k, w in (line.rsplit(' ', 1) for line in (root / 'slopes.txt').read_text().splitlines()))}
unit = 10 ** 27

def smalllog(x):
    """Lower bound by the first 30 positive terms of the atanh expansion."""
    assert 1 <= x <= 2
    a = (x - 1) / (x + 1)
    p = int(unit * a)
    total = 0
    for j in range(1, 61, 2):
        total += 2 * p // j
        p = p * a.numerator ** 2 // a.denominator ** 2
    return Q(total, unit)

def loglo(x):
    assert x >= 1
    z = 0
    while x > 2:
        x /= 2
        z += 1
    return z * smalllog(Q(2)) + smalllog(x)

class A(dict):
    """Sparse affine form. Key -1 denotes its constant term."""

    def __add__(a, b):
        c = A(a)
        if not isinstance(b, dict):
            b = {-1: b}
        for i, x in b.items():
            c[i] = c.get(i, 0) + x
        return c
    __radd__ = __add__

    def __sub__(a, b):
        return a + -b

    def __rsub__(a, b):
        return -a + b

    def __neg__(a):
        return a * -1

    def __mul__(a, x):
        return A(((i, z * x) for i, z in a.items()))
    __rmul__ = __mul__

    def __truediv__(a, x):
        return a * Q(1, x)

def var(lb=0, ub=None):
    i = len(bounds)
    bounds.append((lb, ub))
    return A({i: 1})

def cn(c):
    return A({-1: c})
bounds = []
sa = var(0, Q('.04'))
sc = var(0, Q('.2'))
V = var(0, Q('.16'))
h = [cn(0)] + [var(Q(1, 10 ** 6), None) for i in range(N)] + [cn(C / i / (i - 1)) for i in range(N + 1, M + 1)]
g = [cn(0)] * 3 + [var(0, None) for i in range(3, N + 1)] + [x * Q('.5') for x in h[N + 1:]]
b = [cn(0)] * 4 + [var() for i in range(4, N + 1)] + [h[i] * (Q('.414') * i - Q('.23')) for i in range(N + 1, M + 1)]
r = [cn(0)] + [var() for i in range(N)]
G = [cn(0)] + [var() for i in range(N)]
H = [cn(0)] + [var() for i in range(N)]
for i in range(N + 1, M + 1):
    G.append(G[-1] + g[i])
    H.append(H[-1] + (i + 1) * h[i] + b[i])
S = [cn(0)] + [var(-1) for i in range(1, M + 1)]
cmax = 2 * D + 2
sb = {(i, s): var() for i in range(K, D + 1) for s in range(i + 1, cmax + 1)}
pb = {(i, s): var() for i in range(K, D + 1) for s in range(i + 1, D + 2)}
bp = {(i, d): var() for i in range(K, D + 1) for d in range(i, D + 1)}
fullH = {d: var() for d in range(K, D + 1)}

def QH(d):
    return fullH[d] if d in fullH else H[d]

def savemore(t, y):
    val = cn(0)
    if t <= D:
        for i, s in ((t, y), (t - 1, y - 1)):
            if i >= K and s >= t + 1:
                val += sb[i, min(cmax, s)] - bp[i, t]
    return val
Aplus = {(i, j): var() for i in range(1, rk + 1) for j in range(max(i + 2, 5), K + 2)}

def R(i, s):
    a = r[i] * max(0, s - (max(k[i], K + 1) if i <= rk else k[i])) if i <= N else cn(0)
    if i <= rk:
        for j in range(max(i + 2, 5), min(s, K + 1) + 1):
            a = a + Aplus[i, j]
    return a
eq = []
rows = {}

def ge(a, tag):
    if tag in wanted:
        assert tag not in rows
        rows[tag] = a

def fun(a, c, tag):
    """Record a necessary affine comparison for L(a) <= c."""
    if tag in wanted:
        y = targets[tag]
        assert y > 0
        ge(c + y * a - loglo(1 + y) - y * loglo(1 + 1 / y), tag)
for i in range(1, N + 1):
    eq.extend([G[i] - G[i - 1] - g[i], H[i] - H[i - 1] - (i + 1) * h[i] - b[i]])
    ge(h[i] - h[i + 1], ('h', i))
    if i >= 3:
        ge(g[i] - g[i + 1], ('g', i))
    if K <= i <= D:
        ge(h[i] - g[i] - r[i] - g[D + 1] / 2, ('dirslope', i))
        eq.append(fullH[i] - H[i] - sum((bp[j, i] for j in range(K, i + 1))))
        for d in range(i, D + 1):
            ge(pb[i, d + 1] - bp[i, d], ('pref', i, d))
            ge(sb[i, d + 1] - bp[i, d], ('suf', i, d))
            if d > i:
                ge(pb[i, d] - pb[i, d + 1], ('pref2', i, d))
        for s in range(i + 1, cmax):
            ge(sb[i, s + 1] + g[i] - sb[i, s], ('suf2', i, s))
    ge(h[i] - g[i] - r[i] - g[N + 1] / 2, ('slope', i))
for i in range(1, M + 1):
    fun(2 * h[i], QH(i) - S[i], ('sigma', i))
for i in range(3, N + 2):
    ge(h[i] * Q('1.80') - h[i - 1], ('ratio', i))
ge(h[1] - Q('.346573591'), ('h1',))
ge(hi2 - h[2], ('h2',))
ge(Q('.08891') - h[3], ('h3',))
ge(h[2] - Q('.1439'), ('h2min',))
roles = {q: {i: var(-Q('.3'), Q('.45')) for i in range(2, K + 1)} for q in 'PCOI'}

def gaprole(q, d):
    return roles[q][min(d, K)]
ge(6 * sa - sc, ('sa',))
ge(gaprole('C', 3), ('c3',))
ge(V - Q('.0315'), ('vmin',))
ge(Q('.075') - V, ('vcap',))
for i in range(2, K + 1):
    ge(gaprole('I', i) + Q('.07'), ('lowi', i))
    ge(gaprole('O', i) + Q('.255'), ('lowo', i))
    ge(gaprole('C', i) + Q('.19'), ('lowc', i))
    ge(gaprole('P', i) + Q('.17'), ('lowp', i))
for i in range(2, N + 2):
    ge(S[i] + h[2] + gaprole('I', i), ('sg', i))
    ge(S[i] + gaprole('P', i) + Q('.379'), ('sgp', i))
    ge(S[i] + gaprole('C', i) + Q('.36'), ('sgc', i))
    ge(S[i] + gaprole('O', i) + Q('.56'), ('sgo', i))
ge(S[N + 1] + h[2] + gaprole('O', N), ('tail',))
ge(S[N + 1] * 2 + h[2] - h[N + 1] + gaprole('C', N) + gaprole('P', N), ('tailp',))
ge(G[N] - 2 * b[N + 1] - C / (2 * N), ('tailg',))
ge(g[N] - h[2 * N + 1], ('tailg2',))
for i in range(N + 1, 2 * N + 1):
    for j in range(3, N + 1):
        if ('bal', i, j) in wanted:
            ge(Q('.5') * (2 * j - i - 1) * h[i] + G[i - 1] - G[j - 1] - b[i], ('bal', i, j))
ge(Q('.062') - h[4], ('h4',))
mu = g.copy()
nu = [cn(0)] + g[:-1]
for i in range(3, min(N + 1, 8)):
    mu[i] = var()
    ge(g[i] - mu[i], ('mu', i))
    if i >= 4:
        nu[i] = var()
        ge(g[i - 1] - nu[i], ('nu', i))
phi = {}
for s in range(5, K + 1):
    for u in range(1, (s + 1) // 2):
        phi[s, u] = -var()
        phi[s, s - u] = -phi[s, u]
        if u >= 2:
            ge(phi[s, u] - phi[s, u - 1], ('mon', s, u))
    if s % 2 == 0:
        phi[s, s // 2] = cn(0)

def need(kind, d):
    if d == 1:
        return cn(0)
    if kind in 'PCO':
        return gaprole(kind, d) + (d2 if kind == 'O' and d == 2 else 0) + (V if kind == 'O' else 0)
    if kind == 'T':
        return gaprole('O', d)
    if kind == 'L':
        return gaprole('I', d) - (e3 if d == 3 else single)
    if kind == 'F':
        return gaprole('I', d) - eps
    if kind == 'D':
        return gaprole('I', d) - dbl
    if kind == 'S':
        return gaprole('I', d)
    raise AssertionError(kind)
big = [cn(0)] + [var() for _ in range(1, K + 1)]

def nextkind(kind, i, s):
    if i == 1:
        return 'A' if s == 2 else 'O' if s >= 4 else 'C'
    if i == 2 and kind == 'C' and (s == 3):
        return 'T'
    if i == 2 and kind == 'A':
        return 'P' if s == 3 else 'F' if s == 4 else 'S'
    if i == 3 and kind == 'F':
        return 'L' if s >= 5 else 'D'
    return kind

def short(kind, i, s):
    return V if kind == 'C' and i == 2 and (s == 4) else cn(0)
signatures = root / 'mew_5sign.dat'
assert sha256(signatures.read_bytes()).hexdigest() == '069a9c4d4aaff57611afd3db898c1d620a0d651f5a7f0f180708ed2fcc827afa'
with signatures.open() as f:
    keys = literal_eval(next(f))
    assert sorted(keys.values()) == list(range(len(keys)))
    payments = [var(-Q('.65'), Q('.65')) for _ in keys]
    for j, row in enumerate(f):
        labels = list(map(int, row.split()))
        assert labels and all((0 <= z < len(keys) for z in labels))
        ge(-sum((payments[z] for z in labels)), ('five', j, 10))
states = {('-', ()): cn(0)}
for i in range(1, K + 1):
    new = {}
    for (kind, waiting), old in states.items():
        p = i + len(waiting)
        nk = nextkind(kind, i, K + 1)
        if i == 1:
            nk = 'O'
        boot = old + big[i] + short(kind, i, K + 1)
        for d in range(max(i, 1), K + 1):
            ge(boot - need(nk, d) - (R(i - 1, p) if i >= 2 and d == i else 0), ('exit', i, kind, waiting, d))
        for s in range(max(i + 1, p), K + 1):
            nk = nextkind(kind, i, s)
            pool = waiting + (i,) * (s - p)
            for u in sorted(set(pool)):
                nxt = list(pool)
                nxt.remove(u)
                key = (nk, tuple(nxt))
                a = old + short(kind, i, s)
                if s == 5:
                    if i == 3 and kind == 'F':
                        a = a + top
                    cl = (kind, i, waiting, u)
                    if cl not in keys:
                        continue
                    a = a + payments[keys[cl]]
                if s >= 5:
                    a = a + (s - max(4, i + 1)) * (h[i] - g[i]) + G[i - 1] - G[u - 1] - b[i] + phi[s, u]
                if i == 1 and s == 3:
                    new['T', tuple(nxt)] = cn(0)
                if key not in new:
                    new[key] = var(-1, 1)
                ge(a - new[key], ('dp', i, s, kind, waiting, u))
    for (nk, w), v in new.items():
        p = i + len(w) + 1
        rescue = sum((G[i] - G[u - 1] - mu[i] - (nu[i] if u < i else 0) for u in w), cn(0))
        ge(v + rescue - need(nk, i) - R(i, p) - (R(i - 1, p - w.count(i)) if i >= 2 else 0), ('end', i, nk, w))
    states = new
support = {tag[1:3] for tag in wanted if tag[0] in ('big0', 'big1', 'suf3', 'pref3')}
for s in range(K + 1, 2 * N + 3):
    B = G[s // 2 - 1] + G[(s + 1) // 2 - 1]
    U = G[s - 2]
    for i in range(1, min(N + 1, s)):
        if (i, s) not in support:
            continue
        A0 = (s - max(i + 1, 4)) * (h[i] - g[i]) + G[i - 1] - b[i] - R(i, s)
        a = A0 - (big[i] if i <= K else 0)
        for j, Qj in enumerate((B, U)):
            ge(a - Qj / 2, ('big' + str(j), i, s))
            if K <= i <= D and s <= cmax:
                ge(a - Qj / 2 - sb[i, s], ('suf3', i, s, j))
                if s <= D + 1:
                    ge(a - Qj / 2 - pb[i, s], ('pref3', i, s, j))
for t in range(2, N + 1):
    for d in range(t + 1, M + 1):
        if ('par', t, d) not in wanted and ('sn2', t, d) not in wanted:
            continue
        salvage = savemore(t, d) + (d2 if t == 2 and d >= 5 else 0) + mu[t] * max(0, d - t - 1) + nu[t] * max(0, d - t - 2)
        x = h[t] + (0 if d == M else h[d - 1])
        value = QH(t) + 2 * h[1] + h[2] + R(t - 1, d - 1) + R(t, d) + salvage
        fun(x, S[d] + gaprole('P', d) + value + gaprole('C', t) - h[d], ('par', t, d))
        fun(x, value + gaprole('O', t), ('sn2', t, d))
for index, a in enumerate(eq):
    ge(a, ('eq', index))
obj = sum(h[:N + 1]) + C / N
if __name__ == '__main__':
    assert set(rows) == wanted
    # Each weighted comparison, or signed equality, may be subtracted.
    residue = A(obj)
    for tag, a in rows.items():
        for i, v in a.items():
            assert isinstance(v, (int, Q))
            residue[i] = residue.get(i, 0) - v * weights[tag]
    value = residue.pop(-1, 0)
    # Under objective <= 1 all variables are at most this large. See Section 13 of the paper.
    cap = 10000
    for i, z in residue.items():
        low, high = bounds[i]
        value += z * (low if z >= 0 else cap if high is None else high)
    value = min(value, Q(1))
    assert value > 0
    p = sum((value ** j / factorial(j) for j in range(25)))
    print(len(rows), 'weighted rows checked.')
    print('Lower bound on the base rounded down in units of 10^-9:', int(p * 10 ** 9))
    assert p > Q('2.504227590')
