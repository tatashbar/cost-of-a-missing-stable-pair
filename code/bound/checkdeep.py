"""Verify integer transfers at all changes on a support of six labels.

For each proper prefix try each possible first full event. Each couple
immediately after this event either never moves again or both people
move at least once more. Bound the latter case by maximizing the total
transfer on each line separately, over all nonempty personal continuations.
If this bound is too large, continue the enumeration.
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from functools import cache
from earn import fee
import exactfee
from itertools import permutations

if not __debug__:
    raise RuntimeError('Run without -O.')

labels = range(6)
full = 63


def cycles(allowed, path):
    """The man at each position receives the partner of his successor."""
    choices = allowed[path[-1]]
    if path[0] in choices:
        yield path
    for y in choices:
        if y > path[0] and y not in path:
            yield from cycles(allowed, path + (y,))


@cache
def stabilize(group, cycle):
    """Reject if some renaming fixing every previous event lowers this one."""
    keep = []
    for g in group:
        t = tuple(g[x] for x in cycle)
        j = t.index(min(t))
        t = t[j:] + t[:j]
        if t < cycle:
            return ()
        if t == cycle:
            keep.append(g)
    return tuple(keep)


@cache
def move(person, support, partner, length):
    q, i, arrival = person
    s = support.bit_count()
    assert arrival[partner] >= 0
    if i == 1:
        if s == 3:
            q = 'C' if length == 2 else 'T'
        else:
            q = 'A' if s == 2 else 'O'
    elif i == 2 and q == 'A':
        q = 'P' if s == 3 else 'F' if s == 4 else 'S'
    elif i == 3 and q == 'F':
        q = 'D' if s == 4 else 'L'
    a = list(arrival)
    for y in labels:
        if support >> y & 1 and a[y] == 0:
            a[y] = i
    a[partner] = -1
    return q, i + 1, tuple(a)


def inverted(word, mask, order):
    """Could the new event commute left before a larger event?"""
    for bits, prev in reversed(word):
        if bits & mask:
            break
        if prev > order:
            return True
    return False


def check(six):
    exactfee.check()
    assert all(type(v) is int for v in six.values())
    keys = set()
    prefixes = first_full = later = 0

    @cache
    def suffix(q, i, w):
        # Return (largest total for a nonempty continuation, options by u).
        # A value None in the first field means the person cannot move.
        if i == 6:
            return None, {}
        pool = w + (i,) * (6 - i - len(w))
        nxt = {'-': 'O', 'A': 'S', 'F': 'L'}.get(q, q)
        options = {}
        for u in set(pool):
            key = q, i, w, u
            keys.add(key)
            left = list(pool)
            left.remove(u)
            e, _ = suffix(nxt, i + 1, tuple(left))
            options[u] = six[key], e, key
        best = max(t + max(0, e or 0) for t, e, key in options.values())
        return best, options

    @cache
    def prices(person):
        q, i, a = person
        w = tuple(sorted(t for t in a if t > 0))
        best, options = suffix(q, i, w)
        return best, tuple(options[t or i] if t >= 0 else None for t in a)

    def future(a, b):
        return 0 if a is None or b is None else max(0, a + b)

    def visit(p, men, women, masks, word, group, paid=None, keys_so_far=()):
        nonlocal prefixes, first_full, later
        prefixes += paid is None
        allowed = [[y for y in labels if man[2][p[y]] >= 0] for man in men]
        m = [prices(person) for person in men]
        f = [prices(person) for person in women]
        old = [future(m[x][0], f[p[x]][0]) for x in labels]
        start = sum(old)
        for head in range(5):
            for cycle in cycles(allowed, (head,)):
                keep = stabilize(group, cycle) if len(group) > 1 else group
                if not keep:
                    continue
                support = mask = 0
                for x in cycle:
                    support |= masks[x]
                    mask |= 1 << x
                if paid is not None and support != full:
                    continue
                before = [] if paid is None and support == full else word
                order = len(cycle), cycle
                if inverted(before, mask, order):
                    continue
                new_paid = None
                next_keys = ()
                if support == full:
                    first_full += paid is None
                    later += paid is not None
                    remains = start
                    new_paid = paid or 0
                    changes = []
                    x = cycle[-1]
                    for y in cycle:
                        w = p[y]
                        a, em, ka = m[x][1][w]
                        b, ef, kb = f[w][1][x]
                        changes.extend((ka, kb))
                        new_paid += a + b
                        remains += future(em, ef) - old[x]
                        x = y
                    next_keys = keys_so_far + tuple(changes)
                    assert new_paid <= 0 or new_paid <= fee(next_keys)*10**12, (word, cycle, new_paid, next_keys)
                    if new_paid + remains <= 0:
                        continue
                new_p, new_masks = p.copy(), masks.copy()
                new_m, new_w = men.copy(), women.copy()
                x = cycle[-1]
                for y in cycle:
                    w = p[y]
                    new_p[x], new_masks[x] = w, support
                    new_m[x] = move(men[x], support, w, len(cycle))
                    new_w[w] = move(women[w], support, x, len(cycle))
                    x = y
                visit(new_p, new_m, new_w, new_masks,
                      before + [(mask, order)], keep, new_paid, next_keys)

    people = [('-', 1, tuple(-1 if x == y else 0 for y in labels)) for x in labels]
    visit(list(labels), people, people, [1 << x for x in labels],
          [], tuple(permutations(labels)))
    assert keys == six.keys()
    assert (prefixes, first_full, len(keys)) == (47526, 767233, 145)
    print('Six-label checks passed for', prefixes, 'proper prefixes,',
          first_full, 'first full events,', later, 'later events and',
          len(keys), 'keys.')
