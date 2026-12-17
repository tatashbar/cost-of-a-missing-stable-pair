"""Count stable matchings of a complete strict instance, by three methods.

Usage: python -I code/count_stable.py FILE [--lean] [--brute]
FILE: plain text, comments '#', first n lines men's lists, next n lines women's lists
(1-based, most preferred first); a line may carry a leading label equal to its index
only if its length is n+1 (handled below). --lean: read MR/WR digit tables of the
lefttosolve Lean file instead.
Methods: (A) lattice traversal from the man-optimal matching by eliminating exposed
rotations, every matching checked for blocking pairs; (B) the rotation poset built from
that traversal and its ideals counted by an independent recursion; (C, --brute) direct
backtracking over all perfect matchings with blocking-pair pruning.
"""
import sys, re, time
from functools import lru_cache


def read_plain(path):
    rows = []
    for line in open(path, encoding="utf8"):
        line = line.split("#", 1)[0].strip()
        if line:
            rows.append([int(t) for t in line.split()])
    n = len(rows) // 2
    if len(rows) != 2 * n:
        raise SystemExit("odd number of list lines: %d" % len(rows))
    men = [[x - 1 for x in r] for r in rows[:n]]
    women = [[x - 1 for x in r] for r in rows[n:]]
    return n, men, women


def read_lean(path):
    t = open(path, encoding="utf8").read()
    def num(name):
        return int(re.search(r"^def %s : \S+ := (\d+)" % name, t, re.M).group(1))
    MRi, WRi = num("MRi"), num("WRi")
    dg = lambda T, i: T // 10 ** i % 10
    n = 10
    men = [[dg(MRi, 10 * m + r) for r in range(n)] for m in range(n)]
    women = [[dg(WRi, 10 * w + r) for r in range(n)] for w in range(n)]
    # cross-check with the rank tables
    MR, WR = num("MR"), num("WR")
    for m in range(n):
        for w in range(n):
            assert men[m][dg(MR, 10 * m + w)] == w
            assert women[w][dg(WR, 10 * w + m)] == m
    return n, men, women


def check_complete_strict(n, men, women):
    for side, L in (("man", men), ("woman", women)):
        assert len(L) == n, (side, len(L))
        for i, row in enumerate(L):
            if sorted(row) != list(range(n)):
                raise SystemExit("%s %d: list is not a permutation of 1..%d: %s" % (side, i + 1, n, row))


def solve(n, men, women, brute=False):
    mr = [[0] * n for _ in range(n)]
    wr = [[0] * n for _ in range(n)]
    for m in range(n):
        for r, w in enumerate(men[m]):
            mr[m][w] = r
    for w in range(n):
        for r, m in enumerate(women[w]):
            wr[w][m] = r

    def stable(match):  # match[m] = w
        wife_of = match
        husband = [0] * n
        for m in range(n):
            husband[wife_of[m]] = m
        for m in range(n):
            for w in men[m][:mr[m][wife_of[m]]]:
                if wr[w][m] < wr[w][husband[w]]:
                    return False
        return True

    # man-optimal matching by deferred acceptance
    nxt = [0] * n
    husband = [-1] * n
    free = list(range(n))
    while free:
        m = free.pop()
        w = men[m][nxt[m]]
        nxt[m] += 1
        if husband[w] < 0:
            husband[w] = m
        elif wr[w][m] < wr[w][husband[w]]:
            free.append(husband[w])
            husband[w] = m
        else:
            free.append(m)
    M0 = [0] * n
    for w in range(n):
        M0[husband[w]] = w
    M0 = tuple(M0)
    assert stable(M0)

    def exposed(M):
        hus = [0] * n
        for m in range(n):
            hus[M[m]] = m
        s = [-1] * n
        for m in range(n):
            for r in range(mr[m][M[m]] + 1, n):
                w = men[m][r]
                if wr[w][m] < wr[w][hus[w]]:
                    s[m] = w
                    break
        nextman = [hus[s[m]] if s[m] >= 0 else -1 for m in range(n)]
        rots = []
        seen = [0] * n  # 0 new, 1 on path, 2 done
        for start in range(n):
            if seen[start]:
                continue
            path = []
            m = start
            while m >= 0 and seen[m] == 0:
                seen[m] = 1
                path.append(m)
                m = nextman[m]
            if m >= 0 and seen[m] == 1:
                cyc = path[path.index(m):]
                rots.append(tuple(sorted((x, M[x]) for x in cyc)))
            for x in path:
                seen[x] = 2
        return rots, s

    def eliminate(M, rot, s):
        M2 = list(M)
        for (m, w) in rot:
            M2[m] = s[m]
        return tuple(M2)

    # (A) traversal; record the eliminated set of each matching (determined by the matching)
    elim = {M0: frozenset()}
    order = [M0]
    exposed_at = {}
    i = 0
    while i < len(order):
        M = order[i]
        i += 1
        rots, s = exposed(M)
        exposed_at[M] = rots
        for rot in rots:
            M2 = eliminate(M, rot, s)
            E2 = elim[M] | {rot}
            if M2 in elim:
                assert elim[M2] == E2
            else:
                elim[M2] = E2
                order.append(M2)
    countA = len(order)
    bad = sum(1 for M in order if not stable(M))
    assert bad == 0, "unstable matching reached"
    # woman-optimal check: last matching has no exposed rotation and is unique such
    sinks = [M for M in order if not exposed_at[M]]
    assert len(sinks) == 1

    # (B) rotation poset: sigma requires rho iff rho is eliminated whenever sigma is exposed
    rots = sorted(set().union(*elim.values()))
    idx = {r: k for k, r in enumerate(rots)}
    R = len(rots)
    req = [None] * R
    for M in order:
        E = elim[M]
        for rot in exposed_at[M]:
            k = idx[rot]
            req[k] = set(E) if req[k] is None else req[k] & E
    below = [0] * R
    for k in range(R):
        for r in req[k]:
            below[k] |= 1 << idx[r]
    # transitive closure (already closed in principle; close anyway)
    changed = True
    while changed:
        changed = False
        for k in range(R):
            b = below[k]
            acc = b
            x = b
            while x:
                j = (x & -x).bit_length() - 1
                x &= x - 1
                acc |= below[j]
            if acc != b:
                below[k] = acc
                changed = True
    above = [0] * R
    for k in range(R):
        x = below[k]
        while x:
            j = (x & -x).bit_length() - 1
            x &= x - 1
            above[j] |= 1 << k
    sys.setrecursionlimit(10000)

    @lru_cache(maxsize=None)
    def J(mask):
        if mask == 0:
            return 1
        x = (mask & -mask).bit_length() - 1
        # ideals not containing x: drop x and everything above it
        a = J(mask & ~(above[x] | (1 << x)))
        # ideals containing x: drop x and everything below it
        b = J(mask & ~(below[x] | (1 << x)))
        return a + b

    countB = J((1 << R) - 1)
    stable_pairs = len({(m, M[m]) for M in order for m in range(n)})

    countC = None
    if brute:
        countC = 0
        used = [False] * n
        wife = [-1] * n
        hus = [-1] * n

        def ok(m, w):
            # pair (m,w) with earlier assigned pairs: no blocking pair among assigned people
            for m2 in range(m):
                w2 = wife[m2]
                if mr[m][w2] < mr[m][w] and wr[w2][m] < wr[w2][m2]:
                    return False
                if mr[m2][w] < mr[m2][w2] and wr[w][m2] < wr[w][m]:
                    return False
            return True

        def rec(m):
            nonlocal countC
            if m == n:
                countC += 1
                return
            for w in range(n):
                if not used[w] and ok(m, w):
                    used[w] = True
                    wife[m] = w
                    rec(m + 1)
                    used[w] = False
            wife[m] = -1

        rec(0)
    return countA, countB, countC, R, stable_pairs


if __name__ == "__main__":
    path = sys.argv[1]
    t0 = time.time()
    n, men, women = (read_lean if "--lean" in sys.argv else read_plain)(path)
    check_complete_strict(n, men, women)
    A, B, C, R, sp = solve(n, men, women, brute="--brute" in sys.argv)
    print("file=%s n=%d complete_strict=yes traversal=%d ideals=%d rotations=%d stable_pairs=%d brute=%s time=%.1fs"
          % (path.replace("\\", "/").split("/")[-1], n, A, B, R, sp, C, time.time() - t0))
