"""Second check of the finite comparisons in the section "A general upper bound",
for both tables (universal.txt and sixteen.txt), written from the text of the proof.

Exact fractions for all rational comparisons; interval arithmetic of mpmath
(outward rounding, 60 digits) for every comparison that involves
L(z) = -log(1-exp(-z)) or exp. In this program b is eta of the text, H is Lambda
and D0 is kappa; (4) is the support condition, (5) the basic conditions, (6) the
singleton condition, (7) the parent condition and (8) the small-rank condition. Usage:
    python3 -I code/bound/conditions.py code/bound
"""
import sys
from fractions import Fraction as Fr
from pathlib import Path
from mpmath import iv

iv.dps = 60
folder = Path(sys.argv[1])
fails = []
mins = {}


def need(flag, label):
    if not flag:
        fails.append(label)


def track(name, val):
    if name not in mins or val < mins[name][0]:
        mins[name] = (val,)


def I(q):
    q = Fr(q)
    return iv.mpf(q.numerator) / iv.mpf(q.denominator)


def Liv(z):
    z = I(z) if not isinstance(z, type(iv.mpf(1))) else z
    return -iv.log(1 - iv.exp(-z))


def le(lhs_iv, rhs_iv, label):
    """rigorous lhs <= rhs ; returns lower bound on slack"""
    slack = rhs_iv - lhs_iv
    ok = slack.a >= 0
    need(ok, label)
    return float(slack.a)


# ---------------------------------------------------------------- tables
def load(finite):
    den = 10 ** 12
    if finite:
        rows = [list(map(int, l.split())) for l in (folder / 'sixteen.txt').read_text().split('\n') if l.strip()]
        V, W = [Fr(t, den) for t in rows[-1]]
        rows = rows[:-1]
        assert len(rows) == 15 and all(len(r) == 19 for r in rows)
        N = 15
        h = [None] + [Fr(r[0], den) for r in rows]
        g = [None] + [Fr(r[1], den) for r in rows]
        b = [None] + [Fr(r[2], den) for r in rows]
        Rtab = {i: [Fr(0)] + [Fr(rows[i - 1][3 + s - 1], den) for s in range(1, 17)] for i in range(1, 16)}

        def R(i, s):
            assert 1 <= s <= 16
            return Rtab[i][s]
        return dict(finite=True, N=N, M=15, h=h, g=g, b=b, R=R, V=V, W=W, Rtab=Rtab)
    rows = [list(map(int, l.split())) for l in (folder / 'universal.txt').read_text().split('\n') if l.strip()]
    V, W, C = [Fr(t, den) for t in rows[-1]]
    rows = rows[:-1]
    N = len(rows)
    assert N == 100
    M = 2000
    rho, delta = Fr(414, 1000), Fr(23, 100)
    h = [None] + [Fr(r[0], den) for r in rows]
    g = [None] + [Fr(r[1], den) for r in rows]
    b = [None] + [Fr(r[2], den) for r in rows]
    r_ = [None] + [Fr(r[3], den) for r in rows]
    k_ = [None] + [r[4] for r in rows]
    for i in range(N + 1, M + 1):
        h.append(C / (i * (i - 1)))
        g.append(h[i] / 2)
        b.append((rho * i - delta) * h[i])

    def R(i, s):
        if i > N:
            return Fr(0)
        return r_[i] * max(0, s - k_[i])
    return dict(finite=False, N=N, M=M, h=h, g=g, b=b, R=R, V=V, W=W, C=C, r=r_, k=k_, rho=rho, delta=delta)


def derived(T):
    h, g, b, M = T['h'], T['g'], T['b'], T['M']
    G = [Fr(0)]
    H = [Fr(0)]
    W_ = [Fr(0)]
    for i in range(1, M + 1):
        G.append(G[-1] + g[i])
        H.append(H[-1] + (i + 1) * h[i] + b[i])
        W_.append(W_[-1] + h[i])
    T.update(G=G, H=H, Wsum=W_)


def Tfee(T, i, s):
    V, W = T['V'], T['W']
    if s <= 4 or i >= 4:
        return Fr(0)
    return [(s - 1) * V, 2 * V + (s - 4) * W, W][i - 1]


def A(T, i, s):
    h, g, b, G = T['h'], T['g'], T['b'], T['G']
    return (h[i] - g[i]) * max(0, s - max(4, i + 1)) + G[i - 1] - b[i] - T['R'](i, s) - Tfee(T, i, s)


def fee(T, u, v):
    if u == 1 and v >= 4:
        return T['V']
    if u == 2 and v >= 4:
        return T['W']
    return Fr(0)


def basic(T, name):
    h, g, b, N, M, V, W = T['h'], T['g'], T['b'], T['N'], T['M'], T['V'], T['W']
    need(V >= W >= 0, name + ' V>=W>=0')
    need(all(h[i] >= h[i + 1] for i in range(1, M)) and h[M] > 0, name + ' h nonincreasing positive')
    need(all(0 <= g[i] <= h[i] for i in range(1, M + 1)), name + ' 0<=g<=h')
    need(g[1] == 0 and g[2] == 0, name + ' g1=g2=0')
    need(all(g[i] >= g[i + 1] for i in range(3, M)), name + ' g nonincreasing from 3')
    need(all(b[i] >= 0 for i in range(1, M + 1)) and b[1] == b[2] == b[3] == 0, name + ' b')
    smax = 16 if T['finite'] else 400
    for i in range(1, (15 if T['finite'] else N) + 1):
        vals = [T['R'](i, s) for s in range(1, smax + 1)]
        need(all(x >= 0 for x in vals) and all(vals[s] == 0 for s in range(4)), name + ' R zero <=4 / nonneg %d' % i)
        need(all(vals[t] <= vals[t + 1] for t in range(len(vals) - 1)), name + ' R nondecreasing %d' % i)


def cond4_direct(T, smax, name):
    """(4) for all 1<=u<=i<s, 1<=v<=j<s, u+v<=s, via exact suffix minima over i>=u."""
    G = T['G']
    worst = None
    cnt = 0
    for s in range(4, smax + 1):
        Av = [None] + [A(T, i, s) for i in range(1, s)]
        suf = [None] * (s + 1)
        suf[s] = None
        cur = None
        for i in range(s - 1, 0, -1):
            cur = Av[i] if cur is None else min(cur, Av[i])
            suf[i] = cur
        for u in range(1, s):
            for v in range(u, s - u + 1):
                if v > s - 1:
                    continue
                slack = suf[u] + suf[v] + fee(T, u, v) + fee(T, v, u) - G[u - 1] - G[v - 1]
                cnt += 1
                if worst is None or slack < worst[0]:
                    worst = (slack, s, u, v)
                if slack < 0:
                    need(False, name + ' (4) s=%d u=%d v=%d' % (s, u, v))
    return cnt, worst


def cond4_bruteforce16(T):
    """literal loop of (4) at order 16 (no suffix minima)"""
    G = T['G']
    cnt = 0
    for s in range(4, 17):
        for i in range(1, s):
            for j in range(1, s):
                for u in range(1, i + 1):
                    for v in range(1, j + 1):
                        if u + v > s:
                            continue
                        cnt += 1
                        if A(T, i, s) + A(T, j, s) + fee(T, u, v) + fee(T, v, u) < G[u - 1] + G[v - 1]:
                            need(False, 'sixteen literal (4) %d %d %d %d %d' % (s, i, j, u, v))
    return cnt


def cond8(T):
    """Section 7: separated ranks with Q and (8), s<=2N+2, i<=N."""
    G, N, V, W = T['G'], T['N'], T['V'], T['W']
    cnt = 0
    for s in range(4, 2 * N + 3):
        B = G[s // 2 - 1] + G[(s + 1) // 2 - 1]
        U = G[s - 2] - V
        Tt = G[s - 3] - W
        Q = max(B, U, Tt)
        for i in range(1, min(N, s - 1) + 1):
            if s >= 8 and 2 * i < s:
                req = max(G[i - 1], U - B / 2, Tt - B / 2)
                if i >= 3:
                    req = max(req, G[i - 1] + G[s - i - 1] - B / 2)
            else:
                req = Q / 2
            need(A(T, i, s) >= req, 'universal (8)/Q i=%d s=%d' % (i, s))
            cnt += 1
    # Q dominates RHS minus fees (check the claim itself on all feasible u,v)
    for s in range(4, 2 * N + 3):
        B = G[s // 2 - 1] + G[(s + 1) // 2 - 1]
        Q = max(B, G[s - 2] - V, G[s - 3] - W)
        for u in range(1, s):
            for v in range(1, s - u + 1):
                need(G[u - 1] + G[v - 1] - fee(T, u, v) - fee(T, v, u) <= Q, 'Q claim %d %d %d' % (s, u, v))
    return cnt


def tail_universal(T):
    h, g, b, G, H, N, C, V, W = [T[x] for x in 'h g b G H N C V W'.split()]
    rho, delta, tau = T['rho'], T['delta'], Fr(7, 100)
    r = T['r']
    # slopes for continuation of (8) beyond 2N+2
    for i in range(1, N + 1):
        sl = V if i == 1 else W if i == 2 else 0
        need(h[i] - g[i] - r[i] - sl >= g[N + 1] / 2, 'slope %d' % i)
    need(G[N] >= 2 * b[N + 1] + C / (2 * N), 'unbalanced tail')
    need(rho * (N + 1) > 2 * delta, 'b decreasing in tail')
    need(g[N] >= h[2 * N + 1], 'g_N>=h_{2N+1}')
    for i in range(N + 1, 2 * N + 1):
        for j in range(3, N + 1):
            need((2 * j - i - 1) * h[i] / 2 + G[i - 1] - G[j - 1] >= b[i], 'balanced %d %d' % (i, j))
    # i,j>N : exact formula check of the telescoped identity and the bound on a grid
    for i in (N + 1, N + 2, 150, 300, 1000):
        for j in (N + 1, N + 5, 120, 200, 400):
            if j < i or True:
                lhs = ((2 * j - i - 1) * h[i] / 2 + G[i - 1] - G[j - 1]) / h[i] if i <= T['M'] and j <= T['M'] else None
                if lhs is not None:
                    rhs = Fr(1, 2) * (2 * j - 2 * i - 1 + Fr(i * (i - 1), j - 1))
                    need(lhs == rhs, 'telescoping identity %d %d' % (i, j))
                    need(lhs >= rho * i - delta, 'balanced tail %d %d' % (i, j))
    # quadratic 2i(i-1) - ((1+rho)i - 1/2 - delta)^2 : coefficients and value at N
    a2 = 2 - (1 + rho) ** 2
    a1 = -2 + 2 * (1 + rho) * (Fr(1, 2) + delta)
    a0 = -(Fr(1, 2) + delta) ** 2
    need(a2 > 0 and a1 > 0 and a2 * N * N + a1 * N + a0 > 0, 'quadratic')
    # growth
    need((1 + rho) * C >= 2 + tau, 'growth (1+rho)C')
    need((1 - delta) * C * N >= 2 + tau * (N + 2) and (1 - delta) * C > tau, 'growth second')
    # H increments in tail equal (1+rho)C/d + (1-delta)C/(d(d+1))
    for d in (N + 1, N + 7, 500):
        need(H[d + 1] - H[d] == (1 + rho) * C / d + (1 - delta) * C / (d * (d + 1)), 'H increment %d' % d)


def logs(T, name):
    h, H, N, M, V, W, G = T['h'], T['H'], T['N'], T['M'], T['V'], T['W'], T['G']
    R = T['R']
    D0 = V - W
    fin = T['finite']
    out = {}
    # (5)
    out['2h1-log2'] = le(iv.log(2), I(2 * h[1]), name + ' 2h1>=log2')
    need(h[3] <= Fr(1, 10), name + ' h3<=0.1')
    need(h[1] - h[2] >= D0, name + ' h1-h2>=D0')
    dmax = N if fin else 1500
    mn = 1e9
    for d in range(2, dmax + 1):
        mn = min(mn, le(Liv(2 * h[d]), I(H[d] + h[2]), name + ' sigma_%d>=-h2' % d))
    out['sigma'] = mn
    # a=2,c=1
    out['a2c1'] = le(Liv(2 * h[1] + h[2]), I(3 * h[1] - h[2]), name + ' a=2')
    # singleton d=1,2
    out['single1'] = le(Liv(h[1]) + I(D0), I(H[1] + 2 * h[1]), name + ' singleton d=1')
    out['single2'] = le(Liv(h[2]) + I(D0), I(H[2] + 2 * h[1] + h[2]), name + ' singleton d=2')
    # m>=2 ordinary groups
    mn = 1e9
    for d in range(1, dmax + 1):
        mn = min(mn, le(Liv(2 * h[d]) + I(D0), I(H[d] + h[1]), name + ' group m>=2 d=%d' % d))
    out['group'] = mn
    # (6) singleton d>=3, a>d
    amax = 15 if fin else 300
    mn = 1e9
    cnt6 = 0
    for d in range(3, (15 if fin else N) + 1):
        for a in range(d + 1, amax + 1):
            drop = (not fin) and a == amax
            arg = h[d] + (0 if drop else h[a] + h[a - 1])
            sv = (a - 1) if not fin else a - 1
            mn = min(mn, le(Liv(arg) + I(D0), I(H[d] + 2 * h[1] + h[2] + R(d, a - 1)), name + ' (6) d=%d a=%d' % (d, a)))
            cnt6 += 1
    out['(6)'] = mn
    # (6) with a <= d : claim (5) suffices -- check literally too
    for d in range(3, (15 if fin else 60) + 1):
        for a in range(2, d + 1):
            le(Liv(h[d] + h[a] + h[a - 1]) + I(D0), I(H[d] + 2 * h[1] + h[2]), name + ' (6) a<=d %d %d' % (d, a))
    # (6) for d>N (universal): sigma_{N+1}+h2>=D0 and L(h)-L(2h)<=2h1
    if not fin:
        out['(6)tail'] = le(Liv(2 * h[N + 1]) + I(D0), I(H[N + 1] + h[2]), name + ' (6) tail')
    # (7)
    mn = 1e9
    cnt7 = 0
    for a in range(3, amax + 1):
        drop = (not fin) and a == amax
        for c in range(2, min(a - 1, 15 if fin else N) + 1):
            arg = h[c] + (0 if drop else h[a - 1] + Fr(7, 4) * h[a])
            Dac = R(c - 1, a - 1) + R(c, a)
            mn = min(mn, le(Liv(arg), I(H[a] + H[c] + h[1] + h[2] + Dac) - Liv(2 * h[a]), name + ' (7) a=%d c=%d' % (a, c)))
            cnt7 += 1
    out['(7)'] = mn
    out['counts'] = (cnt6, cnt7)
    if not fin:
        # sanity beyond the proof's finite range: (7) and (6) with full arguments up to a=700 for some c,d
        mn = 1e9
        for a in range(300, 701, 20):
            for c in (2, 3, 5, 10, 50, 100):
                arg = h[c] + h[a - 1] + Fr(7, 4) * h[a]
                Dac = R(c - 1, a - 1) + R(c, a)
                mn = min(mn, le(Liv(arg), I(H[a] + H[c] + h[1] + h[2] + Dac) - Liv(2 * h[a]), name + ' (7)ext a=%d c=%d' % (a, c)))
        out['(7)ext'] = mn
        # (7) with a>c>N directly on a grid (analytic argument covers it)
        mn = 1e9
        for c in range(N + 1, 400, 13):
            for a in list(range(c + 1, c + 40, 3)) + [2 * c, 5 * c, min(M, 8 * c)]:
                if a > M or a <= c:
                    continue
                arg = h[c] + h[a - 1] + Fr(7, 4) * h[a]
                mn = min(mn, le(Liv(arg), I(H[a] + H[c] + h[1] + h[2]) - Liv(2 * h[a]), name + ' (7)tailgrid a=%d c=%d' % (a, c)))
        out['(7)tailgrid'] = mn
        # guard: 2 sigma_{N+1} + h1 + h2 + min_x [tau log x + log(1+2/x^2)] >= log 2
        tau = iv.mpf(7) / 100
        y = iv.mpf(386) / 7
        minval = tau / 2 * iv.log(y) + iv.log(1 + 2 / y)
        out['guardmin>0.1759'] = float((minval - iv.mpf(1759) / 10000).a)
        need(minval.a > iv.mpf(1759).a / 10000, 'guard minimum')
        sig = I(H[N + 1]) - Liv(2 * h[N + 1])
        out['guard'] = le(iv.log(2), 2 * sig + I(h[1] + h[2]) + iv.mpf(1759) / 10000, 'guard')
        # also directly check the minimum is a minimum (grid)
        import math
        f = lambda x: 0.035 * math.log(x * x) + math.log(1 + 2 / x / x)
        need(min(f(1 + t / 100) for t in range(0, 5000)) >= 0.1759, 'guard grid')
    return out


def growth_check(T):
    """sigma_{d+1}-sigma_d >= tau/(d-1) for d in N+1..1999 (interval)"""
    h, H, N, M = T['h'], T['H'], T['N'], T['M']
    tau = Fr(7, 100)
    mn = 1e9
    for d in range(N + 1, M):
        lhs = I(H[d + 1] - H[d]) - (Liv(2 * h[d + 1]) - Liv(2 * h[d]))
        mn = min(mn, le(I(tau / (d - 1)), lhs, 'growth %d' % d))
    return mn


def totals(T):
    h, N = T['h'], T['N']
    if T['finite']:
        W15 = sum(h[1:16])
        b16 = iv.exp(16 * I(W15))
        need(b16.b < 905427, 'sixteen 905427')
        z123 = 5 * sum(h[1:7]) + 11 * sum(h[1:8])
        z124 = 4 * sum(h[1:7]) + 12 * sum(h[1:8])
        e123, e124 = iv.exp(I(z123)), iv.exp(I(z124))
        need(e123.b < 192546, '123')
        # brute force max of sum W_{d_z} over 16 degrees <=15 with sum = 107 (and 108)
        best = {}
        Wd = [sum(h[1:d + 1]) for d in range(16)]
        # DP over persons
        dp = {0: Fr(0)}
        for _ in range(16):
            nd = {}
            for t, val in dp.items():
                for d in range(16):
                    if t + d <= 108:
                        if t + d not in nd or nd[t + d] < val + Wd[d]:
                            nd[t + d] = val + Wd[d]
            dp = nd
        need(dp[107] == z123 and dp[108] == z124, 'degree DP')
        need(max(v for t, v in dp.items() if t <= 107) == z123, 'monotone in total')
        return dict(W15=float(W15), e16=(float(b16.a), float(b16.b)), e123=(float(e123.a), float(e123.b)), e124=(float(e124.a), float(e124.b)))
    S = sum(h[1:N + 1]) + T['C'] / N
    need(S == Fr(95032833701469, 10 ** 14), 'stated total')
    e = iv.exp(I(S))
    need(e.b < iv.mpf('2.586559').a, 'base')
    W15 = sum(h[1:16])
    e16 = iv.exp(16 * I(W15))
    # tail sum identity: sum_{i>N} h_i = C/N
    return dict(S=float(S), expS=(float(e.a), float(e.b)), e16=(float(e16.a), float(e16.b)))


if __name__ == '__main__':
    for fin in (True, False):
        name = 'sixteen' if fin else 'universal'
        T = load(fin)
        derived(T)
        basic(T, name)
        if fin:
            cnt, worst = cond4_direct(T, 16, name)
            cntb = cond4_bruteforce16(T)
            print(name, '(4) suffix-min comparisons', cnt, 'literal', cntb, 'worst slack', float(worst[0]), worst[1:])
        else:
            cnt, worst = cond4_direct(T, 2 * T['N'] + 2, name)
            print(name, '(4) direct through s=202 comparisons', cnt, 'worst slack', float(worst[0]), worst[1:])
            c8 = cond8(T)
            print(name, '(8)/Q comparisons', c8)
            tail_universal(T)
            print(name, 'growth min slack', growth_check(T))
        out = logs(T, name)
        print(name, 'log tests', out)
        print(name, 'totals', totals(T))
    print('FAILURES:', len(fails))
    for f in fails[:40]:
        print('  ', f)
    sys.exit(1 if fails else 0)
