"""Order four: all genuine histories from the identity matching (every cycle of at least two men
that sends each man to a woman he has not held), and the largest number of ideals at each cost.
By the reduction and realization propositions this is the largest number of stable matchings
among profiles with exactly t + 4 stable pairs.  Expected: 8 is the maximum for cost <= 11, 10 at 12.
"""
import itertools
from functools import lru_cache

n = 4


def ideals(word):
    # word: list of frozensets of men; count downward closed sets by branching
    k = len(word)

    @lru_cache(None)
    def rec(e, forbidden):
        if e == k:
            return 1
        S = word[e]
        total = rec(e + 1, forbidden | sum(1 << i for i in S))  # omit e: forbid its men later
        if not any(forbidden >> i & 1 for i in S):
            total += rec(e + 1, forbidden)  # take e
        return total

    return rec(0, 0)


def cycles(men):
    """All cyclic permutations on subsets of size >= 2: yield (support, mapping i -> j means
    i receives j's partner)."""
    for r in range(2, len(men) + 1):
        for sub in itertools.combinations(men, r):
            first = sub[0]
            for perm in itertools.permutations(sub[1:]):
                order = (first,) + perm
                yield sub, {order[t]: order[(t + 1) % r] for t in range(r)}


best = {}
seen = 0


def dfs(partner, held, word, cost):
    global seen
    seen += 1
    j = ideals(word)
    best[cost] = max(best.get(cost, 0), j)
    for sub, mp in cycles(range(n)):
        newp = list(partner)
        ok = True
        for i in sub:
            w = partner[mp[i]]
            if held[i] >> w & 1:
                ok = False
                break
            newp[i] = w
        if not ok:
            continue
        nh = list(held)
        for i in sub:
            nh[i] |= 1 << newp[i]
        dfs(tuple(newp), tuple(nh), word + [frozenset(sub)], cost + len(sub))


dfs(tuple(range(n)), tuple(1 << i for i in range(n)), [], 0)
print('histories (as sequences of events)', seen)
print('largest number of ideals by cost', dict(sorted(best.items())))
assert max(v for c, v in best.items() if c <= 11) == 8 and best[12] == 10
print('passed: H_4 = 8')
