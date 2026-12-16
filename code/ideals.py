"""Direct ideal enumeration for the two exchange words. Python 3, no libraries."""
from itertools import combinations

def word(deleted):
    swaps = []
    for r in range(7):
        for i in range(8):
            j = i ^ r ^ (r + 1)
            if i < j and not (deleted and (r, i, j) == (6, 6, 7)):
                swaps.append((i,j))
    return swaps

def ideals(events):
    # An omitted event locks both participating men against later inclusions.
    # Keep every branch and the matching itself. No compression or DP.
    def visit(k, locked, partners, chosen):
        if k == len(events):
            yield tuple(partners), tuple(chosen)
            return
        i,j = events[k]
        yield from visit(k+1, locked | {i,j}, partners, chosen)
        if i not in locked and j not in locked:
            new = partners[:]
            new[i], new[j] = new[j], new[i]
            yield from visit(k+1, locked, new, chosen+[k])
    yield from visit(0, set(), list(range(8)), [])

original, reduced = word(False), word(True)
assert original[-1] == (6,7) and reduced == original[:-1]
levels = [sum(1 for _ in ideals(original[:4*k])) for k in range(8)]
print('XOR prefix counts:', levels)
full = list(ideals(original))
short = list(ideals(reduced))
assert len(full) == len(set(p for p,h in full)) == 268
assert len(short) == len(set(p for p,h in short)) == 248
assert [(p,h) for p,h in full if 27 not in h] == short
print('Middle swaps, number of ideals, number lost with final swap removed')
for size in range(5):
    for T in combinations(range(4), size):
        selected = [h for p,h in full if tuple(i for i in range(4) if 12+i in h)==T]
        print(T, len(selected), sum(27 in h for h in selected))
print('Lost ideals:', len(full)-len(short))
