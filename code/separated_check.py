"""Random tests of the separated-ranks theorem at order eight (and four).

Men change their lists; a rank q is demoted for man i if some originally later entry precedes
woman i xor q in his new list.  If the demoted ranks (over all men) pairwise differ by at least
four, every demoted pair is in no stable matching, and there are at most I_n - D_n stable
matchings when at least one list changes.  Equality cases: only rank 0 demoted, by a nonempty
subset of one pair {i, i xor 1}.
"""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sm import stable_matchings, xor_profile

I = {4: 10, 8: 268}
D = {4: 2, 8: 20}


def demoted(i, L, n):
    pos = {w: k for k, w in enumerate(L)}
    out = set()
    for q in range(n):
        w = i ^ q
        if any(pos[i ^ r] < pos[w] for r in range(q + 1, n)):
            out.add(q)
    return out


def random_change(n, rng):
    """Pick a separated set of ranks and, for chosen men, demote exactly ranks in the set."""
    while True:
        Q = sorted(rng.sample(range(n - 1), rng.randint(1, 2)))
        if all(b - a >= 4 for a, b in zip(Q, Q[1:])):
            break
    men, _ = xor_profile(n)
    new = [list(l) for l in men]
    for i in range(n):
        if rng.random() < 0.5:
            continue
        L = list(men[i])  # ranks 0..n-1 in order
        for q in Q:
            # move entry of rank q down past some later entries but not past rank q+4's slot
            # implement: pick k in 1..(maximum keeping separation) and move it down k places
            kmax = n - 1 - q
            k = rng.randint(1, min(kmax, 3 + (rng.random() < 0.3) * 4))
            idx = L.index(i ^ q)
            item = L.pop(idx)
            L.insert(min(idx + k, len(L)), item)
        new[i] = L
    return new


def main(trials, seed):
    rng = random.Random(seed)
    tested = 0
    for n in (4, 8):
        men0, women = xor_profile(n)
        for _ in range(trials if n == 8 else 300):
            men = random_change(n, rng)
            if men == men0:
                continue
            dem = {}
            allq = set()
            for i in range(n):
                d = demoted(i, men[i], n)
                dem[i] = d
                allq |= d
            qs = sorted(allq)
            if not all(b - a >= 4 for a, b in zip(qs, qs[1:])):
                continue
            s, pairs, _ = stable_matchings(men, women)
            for i in range(n):
                for q in dem[i]:
                    assert (i, i ^ q) not in pairs, (men, i, q)
            assert s <= I[n] - D[n], (men, s)
            eq_case = qs == [0] and len({i // 2 for i in range(n) if dem[i]}) == 1
            if s == I[n] - D[n]:
                assert eq_case, men
            elif eq_case:
                raise AssertionError(('equality case not attained', men, s))
            tested += 1
    print('tested profiles', tested, 'all passed')


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2000, 1216)
