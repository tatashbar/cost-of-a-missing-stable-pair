"""Recover possible local histories from the missing edges on a fixed XOR side.
Run with Python 3 and assertions enabled. No data files are needed.
"""
from collections import Counter
from itertools import combinations

LABELS = range(8)
EDGES = [(x, y) for x in LABELS for y in LABELS if x ^ y != 7]  # woman, man


def reconstruct(missing):
    # Lists ordered from women's best to worst, with the holes deleted.
    todo = [[x ^ r for r in LABELS if (x, x ^ r) not in missing] for x in LABELS]
    owner = [i ^ 7 for i in LABELS]     # owner[man] = current woman
    walks = [[7] for _ in LABELS]       # XOR values, in decreasing order of women's welfare
    for x in LABELS:
        assert todo[x].pop() == x ^ 7
    word = []
    while any(todo):
        # Look for a directed cycle of next requests.
        seen = set()
        for x in LABELS:
            if x in seen:
                continue
            path = []
            while x not in seen and todo[x]:
                seen.add(x)
                path.append(x)
                x = owner[todo[x][-1]]
            if x in path:
                cycle = path[path.index(x):]
                break
        else:
            return None
        assert len(cycle) >= 2
        mask = 0
        for x in cycle:
            y = todo[x].pop()
            owner[y] = x
            walks[y].append(x ^ y)
            mask |= 1 << y
        word.append(mask)
    word.reverse()     # orient men first
    return word, walks


def supports(word):
    # Count by the support of all omitted events.
    counts = {0: 1}
    for event in word:
        out = {}
        for mask, v in counts.items():
            t = mask | event
            out[t] = out.get(t, 0) + v
            if not mask & event:
                out[mask] = out.get(mask, 0) + v
        counts = out
    return counts


def boundary(counts):
    return [sum(v for s, v in counts.items() if s & d == s) for d in range(256)]


def translate(missing, k):
    return tuple(sorted((x ^ k, y ^ k) for x, y in missing))


def run():
    standard = boundary(supports(reconstruct(())[0]))
    assert standard[255] == 268
    weights = [standard[d] * standard[255 ^ d] ** 2 for d in range(256)]
    assert sum(standard[d] * weights[d] for d in range(1, 255)) == 51824
    high = Counter()
    # All translates have the same count, bridge term and relative rank walks.
    for size in range(1, 5):
        tested = finished = 0
        for missing in combinations(EDGES, size):
            # A lexicographically least translate must contain woman zero.
            if missing[0][0] != 0:
                continue
            orbit = {translate(missing, k) for k in LABELS}
            if missing != min(orbit):
                continue
            tested += len(orbit)
            result = reconstruct(missing)
            if result is None:
                continue
            finished += len(orbit)
            word, walks = result
            counts = supports(word)
            total = sum(counts.values())
            if total < 230:
                continue
            assert all(walk == sorted(walk, reverse=True) for walk in walks)
            e = boundary(counts)
            mixed = sum(e[d] * weights[d] for d in range(1, 255))
            high[total, mixed, missing] += len(orbit)
        print('holes', size, 'tested', tested, 'finished', finished)
    assert sum(high.values()) == 30
    for (v, mixed, representative), multiplicity in sorted(high.items(), reverse=True):
        print('J', v, 'mixed', mixed, 'copies', multiplicity, 'holes', representative)


if __name__ == '__main__':
    run()
