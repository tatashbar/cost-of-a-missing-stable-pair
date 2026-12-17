"""Exact upper bound on full cuts for arbitrary histories on sixteen couples."""
from functools import cache
from itertools import combinations, permutations


@cache
def cycles(labels, budget):
    return [(a,) + rest for a in labels for k in range(1, budget)
            for rest in permutations([b for b in labels if b > a], k)]


@cache
def pairings(labels):
    if not labels:
        return [()]
    return [((labels[0], labels[i]),) + p for i in range(1, len(labels))
            for p in pairings(labels[1:i] + labels[i+1:])]


def play(state, cycle):
    mate, seen = state
    new, used = list(mate), list(seen)
    for a, b in zip(cycle, cycle[1:] + cycle[:1]):
        y = mate[b]
        if seen[a] >> y & 1:
            return None
        used[a] |= 1 << y
        new[a] = y
    return tuple(new), tuple(used)


def possible(n, target):
    """Allow arbitrary intervening cycles and arbitrary arities on a short interval."""
    nodes = [0]*(len(target)+1)

    def visit(state, marks, supports, k, spare):
        nodes[k] += 1
        if k == len(target):
            return True
        for d in range(2, min(n, 2+spare//2)+1):
            for indices in combinations(range(n), d):
                s = 0
                updated = list(supports)
                for i in indices:
                    s |= supports[i]
                if target[k] and s.bit_count() != target[k]:
                    continue
                for i in indices:
                    updated[i] = s
                labels = tuple(sorted(x for i in indices for x in marks[i]))

                def advance(current, credit):
                    for pairs in pairings(labels):
                        after = current
                        for pair in pairs:
                            after = play(after, pair)
                            if after is None:
                                break
                        else:
                            nxt = list(marks)
                            for i, pair in zip(indices, pairs):
                                nxt[i] = pair
                            if visit(after, nxt, updated, k+1, credit):
                                return True
                    for cycle in cycles(labels, credit):
                        after = play(current, cycle)
                        if after is not None and advance(after, credit-len(cycle)):
                            return True
                    return False

                if advance(state, spare-2*(d-2)):
                    return True
        return False

    marks = [(i, i+1) for i in range(0, 2*n, 2)]
    state = tuple(range(2*n)), tuple(3 << (i-i%2) for i in range(2*n))
    spare = 4*(n*(n-1) - len(target))
    result = visit(state, marks, [1 << i for i in range(n)], 0, spare)
    print(n, 'slots, target', target, 'nodes by depth', nodes, flush=True)
    return result


excluded_patterns = [[2]*2 + [3]*4 + [4]*5,
                     [2]*1 + [3]*4 + [4]*7,
                     [2]*2 + [3]*3 + [4]*7,
                     [3]*5 + [4]*7]


def price(n, weights):
    """Bound the sum of the given prices in a gate history on n slots."""
    limit = len(weights)-1
    masks = sorted((s for s in range(1 << n) if 2 <= s.bit_count() <= limit),
                   key=lambda s: (s.bit_count(), s))
    lines = {s: tuple(i for i in range(n) if s >> i & 1) for s in masks}
    capacity = {s: (0, 0, 2, 5, 12)[s.bit_count()] for s in masks}
    # Each active group records its common support S, slots touched Q, and count.
    active = []
    best = visits = exceptions = 0

    @cache
    def choices(s, z):
        def union(q):
            u = 0
            for i in lines[q]:
                u |= z[i]
            return u
        return [q for q in masks if q & s == q and union(q) == s]

    def suffix(q):
        # These earlier groups can all be moved to the end of the prefix.
        keep = 0
        for _, r, count in reversed(active):
            if r & q == r:
                keep += count
            else:
                q &= ~r
        return keep

    def excluded():
        for t in masks:
            if t.bit_count() == 4:
                sizes = [s.bit_count() for s, q, m in active if s & t == s
                         for _ in range(m)]
                if any(sizes[:len(tgt)] == tgt for tgt in excluded_patterns):
                    return True
        return False

    def visit(start, z, score, pairs):
        nonlocal best, visits, exceptions
        visits += 1
        if score > 20 and excluded():
            exceptions += 1
            return
        best = max(best, score)
        for k in range(start, len(masks)):
            s = masks[k]
            a = s.bit_count()
            # Initial two-slot supports are disjoint. Give them consecutive labels.
            if a == 2 and s != 3 << (2*pairs):
                continue
            room = capacity[s] - sum(m for t, q, m in active if t & s == t)
            if room < 1:
                continue
            for q in choices(s, z):
                new = list(z)
                for i in lines[q]:
                    new[i] = s
                upper = min(room, capacity[q] - suffix(q))
                for m in range(1, upper+1):
                    active.append((s, q, m))
                    visit(k+1, tuple(new), score + weights[a]*m, pairs + (a == 2))
                    active.pop()

    visit(0, tuple(1 << i for i in range(n)), 0, 0)
    print(n, 'slots, groups visited', visits, 'exclusions', exceptions, 'bound', best)
    return best


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    assert not possible(3, [0]*6)
    for target in excluded_patterns:
        assert not possible(4, target)
    assert price(2, (0, 0, 1)) == 2
    assert price(4, (0, 0, 2, 1)) == 8
    assert price(6, (0, 0, 2, 2, 1)) == 20
    z = 56
    pairs = 20*z//2
    triples = 8*pairs//4
    quads = 2*triples//4
    full_cuts = 1 + z + pairs + triples + quads
    assert full_cuts == 2297
    print('Full-cut upper bound', full_cuts)
