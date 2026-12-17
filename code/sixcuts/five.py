"""Check short convex intervals of multi-slot changes of a maximum antichain.

The two-slot test allows arbitrary extra cycles before each next marked pair.
The three-slot test has no slack and therefore checks only direct exchanges.
Run with Python 3 and assertions enabled.
"""
from itertools import combinations, permutations


def swap_cycle(state, cycle):
    partners, seen = state
    incoming = [partners[x] for x in cycle[1:] + cycle[:1]]
    if any(seen[x] >> y & 1 for x, y in zip(cycle, incoming)):
        return None
    p, s = list(partners), list(seen)
    for x, y in zip(cycle, incoming):
        p[x] = y
        s[x] |= 1 << y
    return tuple(p), tuple(s)


def start(n, marks):
    state = tuple(range(n)), tuple(1 << x for x in range(n))
    for mark in marks:
        state = swap_cycle(state, mark)
        assert state
    return state


def two_slots(n, target):
    spare = n * (n - 1) - 4 * (target + 1)
    cycles = [c for r in range(2, n + 1) for c in permutations(range(n), r)
              if c[0] == min(c)]
    pairs = [(a, b) for a in cycles for b in cycles
             if a[0] < b[0] and len(a) + len(b) <= 4 + spare and set(a).isdisjoint(b)]
    counts = [0] * (target + 1)

    def descend(state, marks, depth, credit):
        counts[depth] += 1
        assert depth < target
        ancestry = [0] * n
        for flag, mark in enumerate(marks, 1):
            for x in mark:
                ancestry[x] = flag

        def advance(current, anc, extra):
            for a, b in pairs:
                fee = len(a) + len(b) - 4
                if fee > extra:
                    continue
                # Each new mark must be above both marks in the preceding pair.
                if any(not any(anc[x] & bit for x in mark) for mark in (a, b)
                       for bit in (1, 2)):
                    continue
                after = swap_cycle(current, a)
                if after:
                    after = swap_cycle(after, b)
                if after:
                    descend(after, (a, b), depth + 1, extra - fee)
            if extra >= 2:
                for c in cycles:
                    if len(c) > extra:
                        continue
                    after = swap_cycle(current, c)
                    if after:
                        new = anc.copy()
                        flag = 0
                        for x in c:
                            flag |= anc[x]
                        for x in c:
                            new[x] = flag
                        advance(after, new, extra - len(c))

        advance(state, ancestry, credit)

    # Relabel both sides so the initial pair has consecutive labels in cycle order.
    for a in range(2, n - 1):
        for b in range(a, n - a + 1):
            extra = spare - (a + b - 4)
            if extra >= 0:
                marks = tuple(range(a)), tuple(range(a, a + b))
                descend(start(n, marks), marks, 0, extra)
    print(n, "men, two slots, prefixes by depth", counts)


def three_slots():
    marks = [(0, 1), (2, 3), (4, 5)]
    counts = [0] * 7

    def descend(state, current, depth):
        counts[depth] += 1
        assert depth < 6
        for i, j in combinations(range(3), 2):
            a, b = current[i]
            for c, d in (current[j], current[j][::-1]):
                nxt = current.copy()
                nxt[i], nxt[j] = (a, c), (b, d)
                after = swap_cycle(state, nxt[i])
                if after:
                    after = swap_cycle(after, nxt[j])
                if after:
                    descend(after, nxt, depth + 1)

    descend(start(6, marks), marks, 0)
    print(6, "men, three slots, prefixes by depth", counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    two_slots(5, 3)
    two_slots(6, 6)
    three_slots()
