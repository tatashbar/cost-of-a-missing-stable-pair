"""Brute-force tables for the one-list theorem, computed from the definition of blocking pairs,
and exact tests of the three-boundary relations at n = 8 and n = 16.

Closed assignments: matchings of the XOR market of order n in which no pair (i, j) with i != 0
blocks.  Open assignments: for each woman w, stable matchings of the market without man 0 and
woman w (induced lists).  From these we compute nu_n(a), G_n(a) (closed assignments whose first
lower blocker is a), P_n, R_n, L_n and R_n(a) (open assignments whose vacancy first moves at a).
"""
import sys, os, time
from fractions import Fraction as Fr
from collections import Counter


def xor_rank(i, j):
    return i ^ j


def enumerate_assignments(n, skip_man=None, men_set=None, women_set=None, admissible_only_man0=False):
    """Backtracking over men in men_set; women in women_set.  A pair (i,j) blocks if
    i prefers j (smaller XOR) and j prefers i (larger XOR).  If admissible_only_man0, pairs with
    i == 0 are ignored."""
    men = list(men_set)
    women = list(women_set)
    p = {}
    used = set()
    res = []

    def blocks(i, j, pi, pj_man):
        if admissible_only_man0 and i == 0:
            return False
        return (i ^ j) < (i ^ pi) and (pj_man ^ j) < (i ^ j)

    def rec(k):
        if k == len(men):
            res.append(dict(p))
            return
        i = men[k]
        for w in sorted(women, key=lambda j: i ^ j):
            if w in used:
                continue
            ok = True
            for kk in range(k):
                i2 = men[kk]
                w2 = p[i2]
                if blocks(i, w2, w, i2) or blocks(i2, w, w2, i):
                    ok = False
                    break
            if ok:
                p[i] = w
                used.add(w)
                rec(k + 1)
                used.discard(w)
                del p[i]

    rec(0)
    return res


def tables(n):
    full = list(range(n))
    closed = enumerate_assignments(n, men_set=full, women_set=full, admissible_only_man0=True)
    nu = Counter()
    G = Counter()
    I = 0
    for p in closed:
        x = p[0] ^ p[0] ^ p[0]  # man 0's rank is 0 xor p[0] = p[0]
        x = p[0]
        rank = {i: i ^ p[i] for i in full}
        wrank = {p[i]: i ^ p[i] for i in full}
        # z_t: W'_t (women of rank >= t, indexed j^t) minus A_t (men of rank >= t)
        lower = []
        for t in range(n):
            A = {i for i in full if rank[i] >= t}
            W = {j ^ t for j in full if wrank[j] >= t}
            extra = W - A
            assert len(extra) <= 1
            z = extra.pop() if extra else 0
            if t < x and z != 0:
                lower.append(t)
        if not lower:
            nu[x] += 1
            I += 1
        else:
            G[lower[0]] += 1
    P = len(closed)
    Rmove = Counter()
    low = 0
    R = 0
    for w in full:
        opens = enumerate_assignments(n, men_set=range(1, n), women_set=[j for j in full if j != w])
        for p in opens:
            rank = {i: i ^ p[i] for i in range(1, n)}
            wrank = {p[i]: i ^ p[i] for i in range(1, n)}
            wrank[w] = 10 ** 9
            first = 0
            for t in range(n):
                A = {i for i in range(1, n) if rank[i] >= t}
                W = {j ^ t for j in full if wrank[j] >= t}
                extra = W - A
                assert len(extra) == 1
                z = extra.pop()
                if z != 0:
                    first = t
                    break
            Rmove[first] += 1
            R += 1
            # terminal vacancy index at rank n-1: w xor (n-1)
            if (w ^ (n - 1)) < n // 2:
                low += 1
    return dict(I=I, nu=[nu[a] for a in range(n)], G=[G[a] for a in range(n)], P=P, R=R, L=low,
                Rm=[Rmove[a] if a > 0 else 0 for a in range(n)], R0=Rmove[0])


def main():
    Ival = {1: 1, 2: 2, 4: 10, 8: 268, 16: 195472}
    Dval = {1: 1, 2: 1, 4: 2, 8: 20, 16: 5360}
    T = {}
    sizes = [int(a) for a in sys.argv[1:]] or [2, 4, 8, 16]
    for n in sizes:
        t0 = time.time()
        T[n] = tables(n)
        tb = T[n]
        assert tb['I'] == Ival[n]
        assert tb['R0'] == Dval[n]
        assert 2 * tb['L'] == tb['R']
        assert 2 * tb['P'] - tb['I'] == tb['R']
        print(f"n={n} I={tb['I']} P={tb['P']} R={tb['R']} L={tb['L']}")
        print('  nu', tb['nu'])
        print('  G ', tb['G'])
        print('  R(a)', tb['Rm'])
    for n in sizes:
        if n < 8 or n // 4 not in T:
            continue
        m, h = n // 2, n // 4
        Im, Ih, Dm, Dh = Ival[m], Ival[h], Dval[m], Dval[h]
        Rn, Rm_, Rh = T[n]['R'], T[m]['R'], T[h]['R']
        # Lemma (open count), exact
        assert Rn == (3 * Im + 4 * Dm) * Rm_ - 2 * (Ih ** 3 + Dm * (2 * Ih + Dh)) * Rh
        # P recurrence, exact
        Pn, Pm, Ph = T[n]['P'], T[m]['P'], T[h]['P']
        assert Pn == 3 * Im * Pm - 2 * Ih ** 3 * Ph + Dm * (2 * Rm_ - (2 * Ih + Dh) * Rh)
        In, Dn = Ival[n], Dval[n]
        rho = Fr(In, Im * Im)
        dm = Fr(Dm, Im)
        um = Fr(Rm_, Im)
        lam = Fr(Ih * Ih, Im)
        r = lambda N, a: Fr(T[N]['Rm'][a], Ival[N]) if 0 < a < N else Fr(0)
        E = lambda N, a: Fr(T[N]['nu'][a] - T[N]['G'][a], Dval[N])
        for a in range(1, n):
            j = a % m
            if a < h or a > 3 * h:
                assert r(n, a) <= (1 + dm) / rho * r(m, j), (n, a)
            elif h < a < 3 * h and a != m:
                assert r(n, a) <= (1 + dm) / rho * (r(m, j) + r(m, a - h)), (n, a)
        assert rho * r(n, h) <= (1 + dm) * r(m, h) + dm * um
        assert rho * r(n, m) <= dm + (1 + dm) * r(m, h) + dm * um
        assert rho * r(n, 3 * h) <= r(m, h) + dm
        for a in range(1, n):
            j = a % m
            q = a % h
            if 0 < a < h:
                assert E(n, a) >= E(m, j) - r(m, j), (n, a)
            if 3 * h <= a < n:
                assert E(n, a) == E(m, j), (n, a)
            if h < a < 3 * h and a != m:
                assert E(n, a) >= E(m, q) + E(m, h + q) - lam * E(h, q) - r(m, q) - r(m, h + q), (n, a)
        assert E(n, h) >= E(m, h) + 1 - lam - r(m, h) - um / 2
        assert T[n]['G'][m] == 0
        print(f'n={n}: all three-boundary relations hold (exact recurrences and per-rank bounds)')
    if 16 in T:
        I16, D16 = Ival[16], Dval[16]
        for a in range(16):
            E16 = Fr(T[16]['nu'][a] - T[16]['G'][a], D16)
            r16 = Fr(T[16]['Rm'][a], I16)
            assert r16 <= Fr(15, 100)
            assert E16 >= Fr(45, 100) + Fr(165, 100) * r16
            E8 = Fr(T[8]['nu'][a % 8] - T[8]['G'][a % 8], 20)
            assert E16 >= Fr(70, 100) * E8
        assert Fr(T[16]['R'], I16) < Fr(18, 10)
        print('n=16: base inequalities of the induction hold')
    print('passed')


if __name__ == '__main__':
    main()
