#!/usr/bin/env python3
"""Convex switch blocks on three slots, with at most one omitted swap.

Local enumeration used in the exceptional-window lemma. No inputs.
A seat stores the man, his current partner, and a mask of women he met.
The entrance pairs are numbered (0,1), (2,3), (4,5), and women are
numbered by their current partners. x denotes a skipped swap. The two
output slots can always be renamed, so their order is fixed here.
"""
from collections import Counter
from itertools import combinations

if not __debug__:
    raise RuntimeError("Run without -O; this check requires assertions.")

counts = Counter()


def crossed(a, b):
    m, w, past = a
    n, v, seen = b
    if past & (1 << v) or seen & (1 << w):
        return None
    return (m, v, past | (1 << v)), (n, w, seen | (1 << w))


def entrance_pattern(trace):
    """AB, AB, AC, AC, BD, with D in {A,C}, up to relabeling."""
    a, b, c, d, e = map(set, trace)
    return (a == b and c == d and len(a & c) == 1 and
            (a - c) <= e and len(c & e) == 1)


def visit(slots, trace=(), omission=-1):
    depth = len(trace)
    counts[omission, depth] += 1
    assert depth <= 5
    if depth == 5:
        assert omission in (0, 5)
        assert entrance_pattern(trace if omission == 0 else trace[::-1])
        if omission == 0:
            assert 0 in trace[0]
            seen = {m: past for s in slots for m, _, past in s}
            assert seen[0] & (1 << 1) and seen[1] & (1 << 0)
    for i, j in combinations(range(3), 2):
        for flip in (0, 1):
            for skip in ((-1, 0, 1) if omission == -1 else (-1,)):
                updated = list(slots)
                for r, target in enumerate((i, j)):
                    a, b = slots[i][r], slots[j][r ^ flip]
                    updated[target] = (a, b) if skip == r else crossed(a, b)
                if all(updated):
                    if skip != -1 and depth == 4:
                        (_, w, past), (_, v, seen) = updated[(i, j)[skip]]
                        assert past & (1 << v) and seen & (1 << w)
                    visit(tuple(updated), trace + ((i, j),),
                          depth + 1 if skip != -1 else omission)


for start in (-1, 0):  # no entrance omission or an omitted first slot
    initial = tuple(tuple((m, m, 1 << m if s == start else 3 << (2*s))
                          for m in (2*s, 2*s+1)) for s in range(3))
    visit(initial, omission=start)

rows = [[counts[k, h] for h in range(6)] for k in range(-1, 6)]
assert rows == [[1, 6, 30, 48, 72, 0],
                [1, 6, 30, 80, 72, 16],
                [0, 12, 48, 144, 192, 0],
                [0, 0, 60, 96, 96, 0],
                [0, 0, 0, 192, 192, 0],
                [0, 0, 0, 0, 144, 0],
                [0, 0, 0, 0, 0, 48]]
print("omission   depth 0 1 2 3 4 5")
for k, row in enumerate(rows, -1):
    print(f"{k:8}", *row)
print("Verified shapes and both cross visits in every length-five trace.")
