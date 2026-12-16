"""Stable matchings of a complete strict profile, by backtracking from the definition.

men[i] is man i's list of women, best first; women[j] is woman j's list of men, best first.
count(men, women) returns the number of stable matchings, the set of stable pairs and,
optionally, the list of matchings (as tuples p with p[i] = partner of man i).
"""


def prepare(men, women):
    n = len(men)
    mrank = [[0] * n for _ in range(n)]
    wrank = [[0] * n for _ in range(n)]
    for i in range(n):
        for r, j in enumerate(men[i]):
            mrank[i][j] = r
    for j in range(n):
        for r, i in enumerate(women[j]):
            wrank[j][i] = r
    return mrank, wrank


def stable_matchings(men, women, keep=False):
    n = len(men)
    mrank, wrank = prepare(men, women)
    p = [-1] * n
    used = [False] * n
    out = []
    pairs = set()
    count = 0

    def rec(i):
        nonlocal count
        if i == n:
            count += 1
            for k in range(n):
                pairs.add((k, p[k]))
            if keep:
                out.append(tuple(p))
            return
        mi = mrank[i]
        for w in men[i]:
            if used[w]:
                continue
            ok = True
            rw = mi[w]
            ww = wrank[w]
            for k in range(i):
                wk = p[k]
                # (i, wk) blocks?
                if mi[wk] < rw and wrank[wk][i] < wrank[wk][k]:
                    ok = False
                    break
                # (k, w) blocks?
                if mrank[k][w] < mrank[k][wk] and ww[k] < ww[i]:
                    ok = False
                    break
            if ok:
                p[i] = w
                used[w] = True
                rec(i + 1)
                used[w] = False
        p[i] = -1

    rec(0)
    return count, pairs, out


def xor_profile(n):
    men = [sorted(range(n), key=lambda j: i ^ j) for i in range(n)]
    women = [sorted(range(n), key=lambda i: -(i ^ j)) for j in range(n)]
    return men, women


def is_stable(p, men, women):
    n = len(men)
    mrank, wrank = prepare(men, women)
    inv = [0] * n
    for i in range(n):
        inv[p[i]] = i
    for i in range(n):
        for j in range(n):
            if mrank[i][j] < mrank[i][p[i]] and wrank[j][i] < wrank[j][inv[j]]:
                return False
    return True
