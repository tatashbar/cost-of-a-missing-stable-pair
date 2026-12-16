"""Exact local check for the one-list theorem. Only the Python standard library."""
from collections import Counter
from functools import lru_cache


def check(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def localized(n):
    # A state consists of the available men at the start of a rank, the
    # exceptional woman's index (0 for none), the set of earlier blocking
    # ranks, the eventual rank assigned to man 0 (-1 while open), and
    # the input mask minimally required by this path.
    full = (1 << n) - 1

    @lru_cache(None)
    def transitions(t, active, z):
        delta = t ^ (t + 1)
        ordinary = [0]
        for i in range(n):
            j = i ^ delta
            if i >= j or z in (i, j) or 0 in (i, j):
                continue
            if (active >> i) & (active >> j) & 1:
                ordinary += [r | (1 << i) | (1 << j) for r in ordinary]
        out = []
        if not z:
            # Ordinary exclusion or inclusion of the pair containing 0.
            out += [(r, 0) for r in ordinary]
            if active & 1 and (active >> delta) & 1:
                out += [(r | 1 | (1 << delta), 0) for r in ordinary]
        elif z != delta and active & 1 and (active >> (z ^ delta)) & 1:
            # The surplus index stays put.
            out += [(r | 1 | (1 << (z ^ delta)), z) for r in ordinary]
        if active & 1:
            # The surplus index moves. This includes starting or healing it.
            out += [(r | 1, z ^ delta) for r in ordinary]
        return out

    states = Counter({(full, 0, 0, -1, -1): 1})
    for t in range(n - 1):
        following = Counter()
        for (active, z, blocked, rank, first), count in states.items():
            for keep, w in transitions(t, active, z):
                b = blocked | (1 << (t + 1) if w else 0)
                r = rank if rank >= 0 or keep & 1 else t
                q = first if first != -1 else keep | 1
                following[keep, w, b, r, q] += count
        states = following
    normal, extra, short = Counter(), Counter(), Counter()
    for (active, z, blocked, rank, first), count in states.items():
        if z:
            continue
        rank = n - 1 if rank == -1 else rank
        last = active & ~1
        if not blocked:
            normal[rank, first, last] += count
        else:
            a = (blocked & -blocked).bit_length() - 1
            check(1 <= a and blocked >> rank == 0, 'invalid blocker')
            check(blocked >> (a + 1) & 1, 'isolated first blocker')
            extra[a, first, last] += count
            if blocked == 6:  # exactly ranks 1 and 2
                short[a, first, last] += count
    return normal, extra, short


def entrance_weights(n):
    # Number of ordinary local histories ending with every member of S
    # still active. Start with all labels active. At each ordinary transition
    # any collection of complete available pairs can be kept.
    full = (1 << n) - 1
    states = Counter({full: 1})
    for t in range(n - 1):
        d = t ^ (t + 1)
        following = Counter()
        for available, count in states.items():
            choices = [0]
            for i in range(n):
                j = i ^ d
                if i < j and (available >> i) & (available >> j) & 1:
                    choices += [b | (1 << i) | (1 << j) for b in choices]
            for b in choices:
                following[b] += count
        states = following

    def upper_zeta(values):
        for i in range(n):
            for s in range(1 << n):
                if not s & (1 << i):
                    values[s] += values[s | (1 << i)]
        return values

    f = upper_zeta([states[s] for s in range(1 << n)])
    # Two preceding cells. Sum the product over all permissible bridges.
    return upper_zeta([x * x for x in f])


def audit(n):
    normal, extra, short = localized(n)
    weights = entrance_weights(n)
    # Test each of the exterior requirements. For nonempty exit masks
    # each anomalous coefficient is already dominated term by term.
    for (a, q, v), count in extra.items():
        if v:
            check(normal[a, q, v] >= count, (n, a, q, v))
    for table in (normal, extra, short):
        for _, q, _ in table:
            check(q & 1 and all((q >> i & 3) in (0, 3) for i in range(2, n, 2)), q)

    def totals(table, c):
        out = Counter()
        for (a, q, v), count in table.items():
            if not v:
                out[a] += count * weights[c | q]
        return out

    # The neighbor demands are whole adjacent pairs. The all-ones case
    # has weight one and also covers the initial rank group.
    tests = 0
    for mask in range(1 << (n // 2)):
        c = sum(3 << (2 * i) for i in range(n // 2) if mask >> i & 1)
        f, g, h = (totals(table, c) for table in (normal, extra, short))
        for a in range(2, n):
            check(g[a] <= f[a], (n, a, c, g, f))
        check(g[1] + g[2] <= f[1] + f[2], (n, c, g, f))
        check(h[1] <= f[1], (n, c, h, f))
        tests += 1
    print(f'm={n}: ordinary={sum(normal.values())}, extra={sum(extra.values())}, '
          f'input patterns={tests}, all tests passed')


if __name__ == '__main__':
    for m in (2, 4, 8, 16):
        audit(m)
