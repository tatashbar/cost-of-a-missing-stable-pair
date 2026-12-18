"""Rational lower bound for the fixed numerical search, independent of the upper bound."""
from fractions import Fraction as Q
from math import factorial
from ast import literal_eval
from hashlib import sha256
from pathlib import Path
if not __debug__:
    raise RuntimeError('Enable assertions.')
root = Path(__file__).resolve().parent
N, D, K = (414, 62, 9)
M = 4 * N
eps, d2, top, single, e3, dbl = map(Q, ('.15746', '.13', '.01', '0.1605', '0.14', '.20244'))
C = Q('1.430')
peer = Q('.24')
hi2 = Q('.13994')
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
V = var(0, Q('.20'))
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
    return fullH[d] if d in fullH and d > K else H[d]

def savemore(t, y):
    val = cn(0)
    if t <= D:
        for i, s in ((t, y), (t - 1, y - 1)):
            if i >= K and s >= t + 1:
                val += sb[i, min(cmax, s)] - bp[i, t]
    return val

def R(i, s):
    return r[i] * max(0, s - k[i]) if K <= i <= N else cn(0)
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
    if i >= 14:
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
ge(Q('.08918') - h[3], ('h3',))
ge(h[2] - Q('.139904'), ('h2min',))
roles = {q: {i: var(-Q('.3'), Q('.45')) for i in range(2, K + 1)} for q in 'PCOI'}

def gaprole(q, d):
    return roles[q][min(d, K)]
ge(6 * sa - sc, ('sa',))
ge(gaprole('C', 3), ('c3',))
ge(V - Q('.0315'), ('vmin',))
ge(Q('.190') - V, ('vcap',))
for i in range(2, K + 1):
    ge(gaprole('I', i) + Q('.07'), ('lowi', i))
    ge(gaprole('O', i) + Q('.255'), ('lowo', i))
    ge(gaprole('C', i) + Q('.19'), ('lowc', i))
    ge(gaprole('P', i) + Q('.29'), ('lowp', i))
for i in range(2, N + 2):
    ge(S[i] + h[2] + gaprole('I', i), ('sg', i))
    ge(S[i] + gaprole('P', i) + Q('.46'), ('sgp', i))
    ge(S[i] + gaprole('C', i) + Q('.279'), ('sgc', i))
    ge(S[i] + gaprole('O', i) + Q('.56'), ('sgo', i))
ge(S[N + 1] + h[2] + gaprole('O', N) + Q('.0375'), ('tail',))
ge(S[N + 1] * 2 + h[2] - h[N + 1] + gaprole('C', N) + gaprole('P', N), ('tailp',))
ge(G[N] - 2 * b[N + 1] - C / (2 * N), ('tailg',))
ge(g[N] - h[2 * N + 1], ('tailg2',))
for i in range(N + 1, 2 * N + 1):
    for j in range(3, N + 1):
        if ('bal', i, j) in wanted:
            ge(Q('.5') * (2 * j - i - 1) * h[i] + G[i - 1] - G[j - 1] - b[i], ('bal', i, j))
ge(Q('.062') - h[4], ('h4',))
ge(Q('.045') - h[5], ('h5',))
ge(h[5] - Q('.040'), ('h5lo',))
ge(Q('.042') - h[5], ('h5hi',))
ge(Q('.025') - h[7], ('h7',))
ge(h[4] - Q('.055'), ('h4lo',))
ge(Q('.0585') - h[4], ('h4hi',))
ge(h[3] - Q('.08912'), ('h3lo',))
ge(Q('.032') - h[6], ('h6',))
mu = g.copy()
nu = [cn(0)] + g[:-1]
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
        return gaprole(kind, d) + (Q('.02') if kind == 'O' else 0)
    if kind == 'T':
        return gaprole('O', d) - Q('.12')
    if kind == 'L':
        return gaprole('I', d) - (e3 if d == 3 else Q('.163') if d == 4 else Q('.173') if d == 5 else Q('.180'))
    if kind == 'L5':
        return gaprole('I', d) - (Q('.1375') if d == 3 else Q('.1605') if d == 4 else Q('.1705') if d == 5 else Q('.1725'))
    if kind == 'F':
        return gaprole('I', d) - eps
    if kind == 'D':
        return gaprole('I', d) - (dbl if d == 3 else Q('.248') if d == 4 else Q('.264') if d == 5 else Q('.273'))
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
        return 'L5' if s == 5 else 'L' if s >= 5 else 'D'
    return kind

def short(kind, i, s):
    return V if kind == 'C' and i == 2 and (s == 4) else cn(0)
signatures = root / 'rows5.txt'
assert sha256(signatures.read_bytes()).hexdigest() == '069a9c4d4aaff57611afd3db898c1d620a0d651f5a7f0f180708ed2fcc827afa'
with signatures.open() as f:
    keys = literal_eval(next(f))
    assert sorted(keys.values()) == list(range(len(keys)))
    payments = [var(-Q('.65'), Q('.65')) for _ in keys]
    for j, row in enumerate(f):
        labels = list(map(int, row.split()))
        assert labels and all((0 <= z < len(keys) for z in labels))
        types = [list(keys)[z][0] for z in labels]
        ss, ff = types.count('A'), types.count('F')
        has = any(t in ('P', 'C') for t in types)
        entries = [list(keys)[z] for z in labels]
        bonus = 0
        if ss == 8:
            bonus = Q('1.2')
        elif ss == 6 and has:
            bonus = Q('.8')
        elif ss == 2 and has and ff in (2, 4):
            parent_count = sum(q == 'P' and i == 3 for q, i, w, u in entries)
            bonus = (Q('.24') if ff == 2 else Q('.34')) + Q('.08') * parent_count
            if ff == 4 and parent_count == 2 and sum(q == 'S' and i == 3 for q, i, w, u in entries) == 2:
                p4, s4, l4 = (sum(q == key and i == 4 for q, i, w, u in entries) for key in 'PSL')
                bonus = Q('.536') + Q('.044') * p4
                extras = (((0, 22, 44), (8, 31, 53), (15, 38, 61)),
                          ((3, 25, 47), (13, 35, 58), (22, 44, 67)),
                          ((5, 27, 49), (16, 38, 61), (26, 49, 72)))
                bonus += Q(extras[p4][s4][max(0, l4 - 2)], 1000)
        elif ss == 4 and has:
            if any(q == 'C' and u == 1 for q, i, w, u in entries):
                bonus = peer
            elif (sum(q == 'C' and i == 2 for q, i, w, u in entries) == 2 and
                  all(q != 'S' or i != 4 for q, i, w, u in entries)):
                c3 = sum(q == 'C' and i == 3 for q, i, w, u in entries)
                bonus = (Q('.300'), Q('.360'), Q('.428'))[c3]
        if has and 'O' in types:
            bonus += Q('.040') * types.count('D')
        if sorted(types) == ['C', 'F', 'F', 'P']:
            bonus += Q('.060')
        ge(bonus - sum((payments[z] for z in labels)), ('five', j, 10))

# At support six, each state has a variable for a nonempty continuation.
from functools import lru_cache
labels6 = {}
pay6 = {}
first6 = len(bounds)

@lru_cache(None)
def sixenv(kind, i, waiting):
    v = var(-Q('.4'), 2)
    labels6[max(v)] = (kind, i, waiting, 0)
    pool = waiting + (i,) * (6 - i - len(waiting))
    for u in sorted(set(pool)):
        key = kind, i, waiting, u
        t = pay6[key] = var(-Q('.4'), Q('.4'))
        labels6[max(t)] = key
        ge(v - t, ('six_max', key, 0))
        if i < 5:
            rest = list(pool)
            rest.remove(u)
            future = sixenv(nextkind(kind, i, 6), i + 1, tuple(rest))
            ge(v - t - future, ('six_max', key, 1))
    return v

states6 = root / 'states6.txt'
assert sha256(states6.read_bytes()).hexdigest() == '09e2ff120f440016d8c8d204f0638cb23b5940040526c9707560086f68715186'
for line in states6.read_text().splitlines():
    tag, number, kind, i, u, *w = line.split()
    assert tag == 'K'
    if int(u) == 0 and int(i) < 6:
        sixenv(kind, int(i), tuple(map(int, w)))
assert len(pay6) == 145
def fee(keys):
    """Nonnegative allowance in thousandths. Each key must be an actual move."""
    d,w,s,m,h=0,0,0,0,0
    x,y,z,l,c=0,0,0,0,0
    for q,i,b,u in keys:
        if not u:return 0
        if q=='A':m+=1
        if q=='S' and i==3:
            if len(b)==3:s+=1
            if len(b)==2:z+=1
        if q=='D' and i==4:d+=1
        if q=='P' and i==4:
            if not b:x+=1
            if len(b)==1:y+=1
        if i+len(b)==4:w+=1 if q not in 'DFP' else -1
        if q=='D' and i==5 and b==(4,):h+=1
        if q=='C' and i==3 and b==(2,2):c+=1
        if q=='L' and i==4 and b==(2,):l+=1
    if m==4 and d and w<0 and s:
        if d>=4 and h>=4 and s>=4:return 320
        if d>=4:return 190
        return 100
    if x==y==2 and z==4:return 140
    if len(keys)==4 and sum(q=='P' and i==4 and b==(3,) and u==3 for q,i,b,u in keys)==2 and sum(q=='S' and i==3 and b==(2,2) and u==2 for q,i,b,u in keys)==2:return 80
    if l==c==2 and len(keys)==4:return 80
    return 0

cuts = root / 'rows6.txt'
assert sha256(cuts.read_bytes()).hexdigest() == '27db8ee41c50277bcc11c8c09571876cf4dfaa6658560c8a0b44f1dd8df4b04f'
for j, line in enumerate(cuts.read_text().splitlines()):
    ids = [first6 + int(t) for t in line.split()]
    assert ids and all(first6 <= i < len(bounds) for i in ids)
    amount = Q(fee([labels6[i] for i in ids]), 1000)
    ge(amount - sum(A({i: 1}) for i in ids), ('six_row', j))

LIMIT = 28
cost = {}
for s in range(K + 1, LIMIT + 1):
    for i in range(1, s):
        cost[i, s] = var(0, 1)
        if i > 1:
            ge(cost[i, s] - cost[i - 1, s], ('mc', s, i))
    for i in range(1, s // 2 + 1):
        ge(cost[i, s] + cost[s - i, s] - G[i - 1] - G[s - i - 1], ('pc', s, i))

def caps(i, s):
    if s <= LIMIT:
        return (2 * cost[i, s],)
    return G[s // 2 - 1] + G[(s + 1) // 2 - 1], G[s - 2]

for j in range(3, 14):
    ge(g[j] - g[N], ('horizon', j))
    ge(G[13] + G[14] - G[j - 1] - G[28 - j], ('unsorted', j))
ZMAX = 32
zlarge = {(i, s): var(-1, 40) for i in range(1, K + 1) for s in range(K + 1, ZMAX + 1)}
Lend = {i: var(-1, 1) for i in range(2, K + 1)}
pending = {(d, y): var(0, 10) for d in range(2, K + 1) for y in range(d + 1, ZMAX + 1)}

def Xcredit(t, y):
    return pending[t, min(y, ZMAX)] if t >= 2 and y > t else cn(0)

for i in range(1, K + 1):
    for s in range(K + 1, ZMAX + 1):
        B = G[s // 2 - 1] + G[(s + 1) // 2 - 1]
        A0 = (s - max(i + 1, 4)) * h[i] + G[i - 1] - b[i]
        for j, amount in enumerate(caps(i, s)):
            ge(A0 - amount / 2 - zlarge[i, s], ('exitL', i, s, j))
        if s < ZMAX:
            ge(zlarge[i, s + 1] - zlarge[i, s], ('exitM', i, s))
    ge(2 * h[i] - g[ZMAX // 2], ('slopeL', i))

def large(i, t, y=0):
    return zlarge[i, max(y, K + 1)] - g[i] * (t + 1 - max(4, i + 1))

for t in range(2, K + 1):
    for y in range(t + 1, ZMAX + 1):
        ge(Xcredit(t, y) - Xcredit(t, y - 1), ('exitQ', t, y))
        ge(Lend[t] + large(t, t, y) + large(t - 1, t, y - 1) - Xcredit(t, y), ('exitXP', t, y))
for i in range(1, K):
    ge(-r[i], ('noR', i))

dx = cn(0)
ge(-phi[7, 2] - phi[7, 4] - dx, ('dx',))
stop = 3 * h[1] - h[2] - eps + gaprole('P', 2)
for t in (2, 3, 4):
    for y in range(3, 33):
        lhs = (2 * h[1] + h[2] + h[t] + (h[y] + h[y - 1] if y < 32 else 0)) / 2
        rhs = stop + H[t] + h[1] + h[2] + gaprole('C', t) + Xcredit(t, y) + (S[y] + gaprole('P', y) if y < 32 else -Q('.46'))
        fun(lhs, (rhs + (Q('.047') if y == 3 else Q('.097'))) / 2 - V, ('mix', t, y))

states = {('-', ()): cn(0)}
for i in range(1, K + 1):
    new = {}
    for (kind, waiting), old in states.items():
        p = i + len(waiting)
        nk = nextkind(kind, i, K + 1)
        if i == 1:
            nk = 'O'
        ge(old + sum(big[i:K], cn(0)) - need(nk, K), ('exitB', i, kind, waiting))
        for d in range(i, K + 1):
            cash = old + sum((G[i - 1] - G[u - 1] for u in waiting[d - i + 1:]), cn(0)) - need(nk, d)
            if d == i:
                ge(cash + large(i, d) - Xcredit(d, p + 1), ('exitS', i, kind, waiting))
            else:
                ge(cash + sum((large(j, d) for j in range(i, d - 1)), cn(0)) - Lend[d], ('exit', i, kind, waiting, d))
        for s in range(max(i + 1, p), K + 1):
            nk = nextkind(kind, i, s)
            pool = waiting + (i,) * (s - p)
            for u in sorted(set(pool)):
                nxt = list(pool)
                nxt.remove(u)
                key = (nk, tuple(nxt))
                a = old + short(kind, i, s)
                q = 'L' if kind == 'L5' else kind
                if s == 6:
                    cl = q, i, waiting, u
                    if cl not in pay6:
                        continue
                    a = a + pay6[cl]
                if s == 5:
                    if i == 3 and kind == 'F':
                        a = a + top
                    cl = (q, i, waiting, u)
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
                rescue = sum((G[i] - G[u0 - 1] for u0 in nxt), cn(0))
                ge(a + rescue - need(nk, i) - Xcredit(i, min(s, p + 1)), ('end', i, s, kind, waiting, u))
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
        for j, Qj in enumerate(caps(i, s)):
            ge(a - Qj / 2, ('big' + str(j), i, s))
            if K <= i <= D and s <= cmax:
                ge(a - Qj / 2 - sb[i, s], ('suf3', i, s, j))
                if s <= D + 1:
                    ge(a - Qj / 2 - pb[i, s], ('pref3', i, s, j))
# Reverse ranks shared by a parent line and child line.
lcap,spread,wide=44,6,6
dad,minpair = {},{}
for d in range(K+2,min(lcap,N)+1):
    i=d-1
    rankcap=d+spread
    lo=max(K,d-1-wide)
    # Common previous support p is the actual size at parent index d-2.
    prev={p:cn(0) for p in range(d-1,rankcap)}
    if d<=D:
        j=d-2
        for p in range(d-1,rankcap):
            z=prev[p]=var(0,20)
            base=(p-j-1)*(h[j]-g[j])+G[j-1]-b[j]+g[j]*max(0,p-d-1)-bp[j,d]
            if j==K:base-=big[K]
            for kk,q in enumerate(caps(j,p)):
                ge(base-q/2-z,('prevcost',d,p,kk))
        for j in range(lo,d-2):
            for p in range(d-1,rankcap):
                if p<=d:
                    last=pb[j,p]
                else:
                    z=var(0,1)
                    ge(last-z,('stair',d,p,j,-1))
                    base=(p-j-1)*(h[j]-g[j])+G[j-1]-b[j]+g[j]*max(0,p-d-1)
                    if j==K:base-=big[K]
                    for kk,q in enumerate(caps(j,p)):
                        ge(base-q/2-z,('stair',d,p,j,kk))
                    last=z
                prev[p]+=last-bp[j,d]
    # At s=d the final arrival is d. For s>d the last two partners
    # include one (p=d) or two (p=d-1) arrivals at least d-1.
    lastbonus={s:cn(0) for s in range(d,rankcap)}
    if d<=D:
        for s in reversed(range(d,rankcap)):
            z=lastbonus[s]=var(0,1)
            cap=2*d if s==d else 2*d-2
            if s==d or s==rankcap-1:
                ge(sb[d,cap]+g[d]*(cap-d-1)+R(d,cap)-bp[d,d]-z,('lastcarry',d,s))
                stop=cap
            else:
                ge(lastbonus[s+1]-z,('lastcarry',d,s))
                stop=s+1
            for w in range(max(d+1,s),stop):
                cost0=(w-d-1)*h[d]+G[d-1]-b[d]-bp[d,d]
                for u in ((d,) if s==d else (d-1,d)):
                    if w<=LIMIT:
                        for v in range(1,w-u+1):
                            ge(cost0+cost[v,w]-G[u-1]-G[v-1]-z,('last',d,s,u,w,v))
                    else:
                        ge(cost0+Q(1, 2)*(G[w//2-1]+G[(w+1)//2-1])-G[u-1]-G[w-u-1]-z,('last',d,s,u,w,0))
    for s in range(d,rankcap):
        y=dad[d,s]=var(0,20)
        base=(s-d)*(h[i]-g[i])+G[i-1]-b[i]+g[i]*max(0,s-d-1)
        if d<=D:base-=bp[i,d]
        for j,q in enumerate(caps(i,s)):
            ge(base-q/2-y,('rank',d,s,j))
        if s<=LIMIT:
            f=dad[d,s,1]=var(0,20)
            for j in range(1,s-d+2):
                ge(base+cost[j,s]-G[d-2]-G[j-1]-f,('dc',d,s,j))
        else:dad[d,s,1]=base+Q(1, 2)*(G[s//2-1]+G[(s+1)//2-1])-G[d-2]-G[s-d]
    for t in range(2,min(D+1,d)):
        y=minpair[t,d]=var(0,20)
        for s in range(d,rankcap+1):
            for p in (range(d-1,s+1) if s<rankcap else (d-1,)):
                if t<=K:
                    child=Lend[t]+large(t,t,min(s,ZMAX))+large(t-1,t,min(p,ZMAX))
                else:
                    child=(sb[t,min(cmax,s)]-bp[t,t]+R(t,s)+g[t]*(s-t-1)
                           +sb[t-1,min(cmax,p)]-bp[t-1,t]+R(t-1,p)+g[t-1]*max(0,p-t-1))
                if s==rankcap:
                    cases=(cn(0),)
                elif p==d-1:
                    cases=(prev[p]+dad[d,s,1]+lastbonus[s],)
                elif p==d:
                    cases=(prev[p]+dad[d,s]+lastbonus[s],)
                    if s>d:cases+=(prev[p]+dad[d,s,1],)
                else:
                    cases=(prev[p]+dad[d,s],)
                for kk,father in enumerate(cases):
                    ge(father+child-y,('pair',d,s,p,t,kk))
grant_rows = {(4, 7): (372, 24), (4, 8): (430, 5), (5, 8): (372, 24), (5, 9): (400, 12), (6, 9): (372, 24), (6, 10): (380, 20), (6, 11): (420, 7), (7, 11): (372, 24), (7, 12): (390, 16), (7, 13): (430, 5), (8, 12): (372, 24), (8, 13): (372, 24), (8, 14): (390, 16), (8, 15): (430, 5), (9, 14): (372, 24), (9, 15): (380, 20), (9, 16): (400, 12), (9, 17): (440, 3), (10, 16): (372, 24), (10, 17): (380, 20), (10, 18): (405, 11), (10, 19): (440, 3), (11, 18): (372, 24), (11, 19): (395, 14), (11, 20): (420, 7), (12, 20): (380, 20), (12, 21): (400, 12), (12, 22): (430, 5), (13, 22): (385, 18), (13, 23): (410, 9), (13, 24): (430, 5)}
for t in range(2, N + 1):
    for d in range(t + 1, M + 1):
        if (t, d) in grant_rows:
            ratio, award = grant_rows[t, d]
            ge(Q(ratio, 100) * h[d] - h[t] - h[d - 1], ('vratio', t, d))
        else:
            award = 0
        if ('par', t, d) not in wanted and ('sn2', t, d) not in wanted:
            continue
        salvage = Xcredit(t, d) if t <= K else savemore(t, d) + mu[t] * max(0, d - t - 1) + nu[t] * max(0, d - t - 2)
        x = h[t] + (0 if d == M else h[d - 1])
        value = QH(t) + 2 * h[1] + h[2]
        saved = (R(t - 1, d - 1) + R(t, d) if t > K else 0) + salvage
        fun(x, S[d] + gaprole('P', d) + value + gaprole('C', t) + minpair.get((t, d), saved) + Q(award, 1000) - h[d], ('par', t, d))
        if d < M:
            fun(x, value + saved + gaprole('O', t), ('sn2', t, d))
    for mult in range(4, 13):
        y = mult * N
        add = 0 if mult == 12 else C / ((y + N - 1) * (y + N - 2))
        credit = Xcredit(t, y) if t <= K else (savemore(t, y) + mu[t] * (y - t - 1) +
            nu[t] * (y - t - 2) + R(t, y) + R(t - 1, y - 1))
        fun(h[t] + add, QH(t) + 2 * h[1] + h[2] + credit + gaprole('O', t), ('sn2', t, y))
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
    # Under objective <= 1 all variables are at most this large. See DUAL.md.
    cap = 8 * N + K - 2 + 2 * D
    assert max(40, cmax) <= cap < 10000
    assert K <= 12 and C * (Q('1.414') * (N + 1) + Q('.77')) <= 2 * N * (N + 1)
    for seq, ceiling in ((h, 1), (g, 1), (r, 1), (b, 10), (big, 10), (G, 1),
                         (pb.values(), cmax), (sb.values(), cmax), (bp.values(), cmax)):
        for entry in seq:
            if -1 not in entry and len(entry) == 1:
                j = max(entry)
                assert entry[j] == 1 and bounds[j][1] is None
                bounds[j] = bounds[j][0], ceiling
    for i, z in residue.items():
        low, high = bounds[i]
        value += z * (low if z >= 0 else cap if high is None else high)
    value = min(value, Q(1))
    assert value > 0
    p = sum((value ** j / factorial(j) for j in range(25)))
    print(len(rows), 'weighted rows checked.')
    print('Lower bound on the base rounded down in units of 10^-9:', int(p * 10 ** 9))
