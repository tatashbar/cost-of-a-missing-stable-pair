#!/usr/bin/env python3
"""Check the bounds for unrestricted departures at small cell counts.

Run with Python 3.9+ and assertions enabled. The optional argument is
stdout of the preceding departure check. Only the width 5, 6, 7 envelope maxima are needed.
"""
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product, combinations
from math import comb
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Use Python without -O")
path = Path(sys.argv[1]) if len(sys.argv) > 1 else next(
    p for name in ("seven.txt", "six.txt", "short.txt")
    if (p := Path(__file__).with_name(name)).exists())
raw = {}
for line in path.read_text().splitlines():
    if line.startswith("cost nodes"):
        break
    if not line or not line[0].isdigit():
        continue
    width, cost, keys, maximum, *_ = map(int, line.split())
    if width in (5, 6, 7):
        raw[width, cost] = maximum

# M[k][t] bounds the number of ideals at cost at most t.
M = [[1], [1], [1, 1, 2], [1, 1, 2, 2, 3, 3, 3]]
def check_four():
    # The active side indexes positions. Enumerate *all* chronological
    # cycle histories without a partner return, starting at the identity.
    maxima = [0] * 13
    def visit(p, seen, filters):
        count = len(filters)
        degrees = sorted(len(a) for a in seen)
        cost = sum(degrees) - 4
        maxima[cost] = max(maxima[cost], count)
        if count >= 4:
            assert min(degrees) >= 2
        if count >= 6:
            assert min(degrees) >= 3 or degrees.count(4) >= 2
        if count >= 7:
            assert min(degrees) >= 3
        if count >= 9:
            assert min(degrees) == 4 and count == 10
            # At a fixed terminal edge there are at most two ideals:
            # the omitted filter must avoid this position.
            for i in range(4):
                assert sum(not (m >> i & 1) for m in filters) <= 2
        for k in (2, 3, 4):
            for cycle in permutations(range(4), k):
                if cycle[0] != min(cycle):
                    continue
                if any(p[cycle[j-1]] in seen[i] for j, i in enumerate(cycle)):
                    continue
                q, new_seen = p.copy(), seen.copy()
                for j, i in enumerate(cycle):
                    q[i] = p[cycle[j-1]]
                    new_seen[i] = seen[i] | {q[i]}
                b = sum(1 << i for i in cycle)
                visit(q, new_seen, [m | b for m in filters] +
                      [m for m in filters if not (m & b)])
    visit(list(range(4)), [{i} for i in range(4)], [0])
    return [max(maxima[:j+1]) for j in range(13)]

M.append(check_four())
assert M[4][::2] == [1, 2, 4, 5, 7, 8, 10]
for k in (5, 6, 7):
    M.append([max(raw[k, r] for r in range(t+1)) for t in range(k*(k-1)+1)])
assert [row[-1] for row in M] == [1, 1, 2, 3, 10, 20, 48, 96]
print("History maxima", [row[-1] for row in M])

# A partial loopless map on a residual set can be extended to a total one.
def triples(m):
    sets = list(combinations(range(m), 3))
    best2 = best3 = 0
    for d in product(*(set(range(m)) - {i} for i in range(m))):
        rich = closed = 0
        for T in sets:
            a, b, c = T
            arcs = (d[a] in T) + (d[b] in T) + (d[c] in T)
            rich += arcs >= 2
            closed += arcs == 3
        best2, best3 = max(best2, rich), max(best3, closed)
    return best2, best3

for m in range(3, 8):
    assert triples(m) == (m//2*(m-2), m-2)
print("Triple bounds checked")

def closed_quartets(q, r, s):
    m = 8 - 2*q - 3*r - 4*s
    return 0 if m < 0 else comb(q, 2) + q*comb(m, 2) + r*m + s
assert max(closed_quartets(*v) for v in product(range(5), range(3), range(3))) == 15
if_ten = max(10000 + b**4 + 16*2**4 + 16*e**4 + 36**2
             for b, e in ((10, 2), (8, 3)))
if_smaller = 2*8**4 + 5*6**4 + 8*5**4 + 55*3**4
four = Fraction(max(if_ten, if_smaller), 2)
print("Size four", four)

def history_limit(c):
    while c and c[0] == 1:
        c = tuple(min(len(c)-1, a) for a in c[1:])
    return M[len(c)][sum(c)-len(c)]

rows5 = ((2, 38, 160, 240, 3240), (6, 112, 490, 710, 0),
         (10, 192, 790, 1210, 0))
row6 = (1, 63, 260, 460, 660, 860)
for c in combinations_with_replacement(range(1, 6), 5):
    charged = 0
    for j, row in enumerate(rows5, 1):
        charged += sum(sum(row[:a]) for a in c)
        assert charged >= 10 * j*j * history_limit(c)**2
for c in combinations_with_replacement(range(1, 7), 6):
    assert sum(sum(row6[:a]) for a in c) >= 6 * history_limit(c)**2

costs5 = (lambda m: comb(m, 3), lambda m: m//2*(m-2), lambda m: m-2)
five = [Fraction(8 * sum(x*f(7-i) for i, x in enumerate(row)), 10)
        for row, f in zip(rows5, costs5)]
six = Fraction(8 * sum(x*comb(7-i, 2) for i, x in enumerate(row6)), 6)
print("Size five", *five)
print("Size six before bonuses", six)

V = 120
def bonus(u):
    # The first r marked six-sets have intersection of size 8-2r.
    def search(r, prod, upper):
        if r == u:
            return 0
        limit = min(upper, V**r * M[6-2*r][-1] // prod)
        return max([0] + [i*i + search(r+1, prod*i, i) for i in range(1, limit+1)])
    return 3 * search(0, 1, 48)

extras = [bonus(u) for u in (3, 4)]
assert extras == [10515, 12243]
print("Bonuses for at most three or four pairs", *extras)

def seven_bound():
    cost = [next(i for i, x in enumerate(M[7]) if x >= h) for h in range(97)]
    best = 0
    def search(r, prod, used, upper, score):
        nonlocal best
        best = max(best, score)  # end with zeroes
        if r == 8:
            return
        limit = min(upper, V**r * M[7-r][-1] // prod)
        for i in range(limit, 0, -1):
            if score + (8-r)*i*i <= best:
                break
            if used + cost[i] <= 42*(r+1) - 3*r*(r+1):
                search(r+1, prod*i, used+cost[i], i, score+i*i)
    search(0, 1, 0, 96, 0)
    return best

seven = seven_bound()
assert seven == 21882
print("Size seven", seven)
answer = four + six + seven + max(sum(five)+extras[0], sum(five[:2])+extras[1])
print("Total", answer, "<", 25912+248**2-V**2)
assert answer == Fraction(2167303, 30) and answer < 25912+248**2-V**2
