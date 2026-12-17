"""Checks for the construction with d distinguished pairs. Requires thin.py."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # lets python -I find thin.py
from thin import short_word, boundary


def word(n, d):
    assert n >= 4 and n & (n-1) == 0 and 1 <= d <= n//4
    if d == 1:
        slots = [(i, i+1) for i in range(0, n-2, 2)]
        return short_word(n), slots, [(n-1, n-2)]
    m = n//2
    a, b = d//2, d-d//2
    u, left, low = word(m, a)
    v, right, high = word(m, b)

    def shift(w):
        return [(i+m, j+m) for i, j in w]

    v, right, high = map(shift, [v, right, high])
    ordinary = []
    exceptional = []
    for (i, j), (x, y) in zip(left[b:], right[a:]):
        ordinary += [(i, x), (j, y)]
    for (A, B), (C, D) in zip(left[:b]+right[:a], high+low):
        exceptional += [(A, C), (C, D), (C, B)]
    first = u+v
    return first+ordinary+exceptional+first[::-1], left+right, low+high


def check_all(n, d, xo):
    events, slots, holes = word(n, d)
    assert len(events) == n*(n-1)//2-d
    assert len(holes) == d and len(slots) == n//2-d
    assert sorted(x for pair in slots+holes for x in pair) == list(range(n))
    p = list(range(n))
    seen = [{i} for i in p]
    past = [0]*n
    below = []
    for j, (x, y) in enumerate(events):
        p[x], p[y] = p[y], p[x]
        for i in (x, y):
            assert p[i] not in seen[i]
            seen[i].add(p[i])
        if n <= 16:
            below.append(past[x] | past[y])
            past[x] = past[y] = below[-1] | (1 << j)
    misses = {c: {p[u], u} for c, u in holes}
    assert all(set(range(n))-s == misses.get(i, set()) for i, s in enumerate(seen))
    if n > 16:
        return
    comp = [m | 1 << j for j, m in enumerate(below)]
    for j, m in enumerate(below):
        for i in range(j):
            if m >> i & 1:
                comp[i] |= 1 << j

    def visit(options, uncovered, depth):
        count, full = 1, int(not uncovered)
        if not uncovered:
            assert depth == n//2-d
        while options:
            item = options & -options
            options -= item
            allowed = ~comp[item.bit_length()-1]
            c, f = visit(options & allowed, uncovered & allowed, depth+1)
            count += c
            full += f
        return count, full

    all_bits = (1 << len(events))-1
    count, fronts = visit(all_bits, all_bits, 0)
    assert 3*2**d*xo[n] <= 2*5**d*count
    assert 9*4**d*count <= 8*3**d*xo[n]
    if n <= 8:
        values = boundary(n, events)
        assert values == boundary(n, events[::-1])
        energy = sum((x*y)**2 for x, y in zip(values, values[::-1]))
        assert 9*16**d*energy <= 8*9**d*xo[2*n]
    print(n, 'deficit', d, 'swaps', len(events), 'ideals', count,
          'frontier size', n//2-d, 'number of frontiers', fronts)


if __name__ == '__main__':
    x = {4: 10, 8: 268, 16: 195472}
    for n in (4, 8, 16, 32, 64, 128):
        for d in range(1, n//4+1):
            check_all(n, d, x)
        if n > 16:
            print(n, 'all', n//4, 'deficits checked for partner visits')
