"""Direct check of the three order-eight histories of Theorem spectrum8 (code/spectrum8_words.txt).

For each word (a list of cycles on men 0..7; in a cycle (m0 m1 ... mk) man m_i takes the
partner of m_{i+1}), starting from the matching man i - woman i:
  1. check genuineness (no man returns to an earlier partner);
  2. count ideals of the event order by the recursion J(S) = J(S minus up(e)) + J(S minus down(e));
  3. build the realized profile (men list partners in order of meeting, women in reverse order of
     meeting, unmet partners appended) and count stable matchings by brute force over all 8!
     bijections.
Usage: python -I verify_profiles.py words.txt profiles_out.txt
Each input line: "<label> : c1 c2 ..." where every ci is a string of digits (one cycle).
"""
import sys, itertools
from functools import lru_cache

def run(word):
    n = 8
    partner = list(range(n))
    seen = [{i} for i in range(n)]
    men_order = [[i] for i in range(n)]
    women_order = [[i] for i in range(n)]
    for cyc in word:
        new = {}
        k = len(cyc)
        for i in range(k):
            new[cyc[i]] = partner[cyc[(i + 1) % k]]
        for m, w in new.items():
            if w in seen[m]:
                return None
            seen[m].add(w)
            men_order[m].append(w)
            women_order[w].append(m)
            partner[m] = w
    return men_order, women_order

def ideals(word):
    E = len(word)
    sup = [set(c) for c in word]
    below = [0] * E
    for j in range(E):
        for i in range(j):
            if sup[i] & sup[j]:
                below[j] |= 1 << i
    # transitive closure
    for j in range(E):
        b = below[j]
        for i in range(j):
            if b >> i & 1:
                below[j] |= below[i]
    above = [0] * E
    for j in range(E):
        for i in range(E):
            if below[j] >> i & 1:
                above[i] |= 1 << j
    @lru_cache(maxsize=None)
    def J(S):
        if S == 0:
            return 1
        e = (S & -S).bit_length() - 1
        up = (above[e] | (1 << e)) & S
        dn = (below[e] | (1 << e)) & S
        return J(S & ~up) + J(S & ~dn)
    return J((1 << E) - 1)

def profile(men_order, women_order):
    n = 8
    mp = [list(o) + [w for w in range(n) if w not in o] for o in men_order]
    wp = [list(reversed(o)) + [m for m in range(n) if m not in o] for o in women_order]
    return mp, wp

def count_stable(mp, wp):
    n = 8
    mr = [[0] * n for _ in range(n)]
    wr = [[0] * n for _ in range(n)]
    for m in range(n):
        for r, w in enumerate(mp[m]):
            mr[m][w] = r
    for w in range(n):
        for r, m in enumerate(wp[w]):
            wr[w][m] = r
    # better[m] = list of women m prefers to w (as bitmask) indexed by w
    cnt = 0
    for p in itertools.permutations(range(n)):
        inv = [0] * n
        for m in range(n):
            inv[p[m]] = m
        ok = True
        for m in range(n):
            rm = mr[m][p[m]]
            for w in mp[m][:rm]:
                if wr[w][m] < wr[w][inv[w]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            cnt += 1
    return cnt

def parse(line):
    lab, rest = line.split(':', 1)
    word = [[int(ch) for ch in tok] for tok in rest.split()]
    return lab.strip(), word

def main():
    inp, outp = sys.argv[1], sys.argv[2]
    out = open(outp, 'w')
    for line in open(inp):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        lab, word = parse(line)
        r = run(word)
        if r is None:
            print(lab, 'NOT GENUINE'); out.write(f'{lab}: NOT GENUINE\n'); continue
        mo, wo = r
        cost = sum(len(c) for c in word)
        J = ideals(word)
        mp, wp = profile(mo, wo)
        s = count_stable(mp, wp)
        pairs = sum(len(o) for o in mo)
        msg = f'{lab}: cost {cost} events {len(word)} stable pairs {pairs} ideals {J} stable matchings {s}'
        print(msg)
        out.write(msg + '\n')
        out.write('  men (most preferred first):\n')
        for m in range(8):
            out.write(f'    m{m}: ' + ' '.join(f'w{w}' for w in mp[m]) + '\n')
        out.write('  women (most preferred first):\n')
        for w in range(8):
            out.write(f'    w{w}: ' + ' '.join(f'm{m}' for m in wp[w]) + '\n')
        out.flush()

if __name__ == '__main__':
    main()
