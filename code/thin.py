"""Check the recursive examples at dyadic orders and the ratio bounds."""
from fractions import Fraction


def xor_word(n):
    return [(x, x ^ d) for r in range(n-1) for d in [r ^ (r+1)]
            for x in range(n) if x < x ^ d]


def short_word(n):
    assert n >= 4 and not n & (n-1)
    if n == 4:
        return [(0, 1), (0, 2), (2, 3), (2, 1), (0, 1)]
    m = n//2
    first = xor_word(m)+[(a+m, b+m) for a, b in short_word(m)]
    a, b, c, d = m-2, m-1, n-1, n-2
    bridge = [(i, m+i) for i in range(m-2)] + [(a, c), (c, d), (c, b)]
    return first+bridge+first[::-1]


def direct(n, word):
    # Build the event order and enumerate antichains once each.
    past = [0]*n
    pred = []
    for j, (a, b) in enumerate(word):
        p = past[a] | past[b]
        pred.append(p)
        past[a] = past[b] = p | (1 << j)
    comparable = [p | (1 << j) for j, p in enumerate(pred)]
    for j, p in enumerate(pred):
        while p:
            t = p & -p
            comparable[t.bit_length()-1] |= 1 << j
            p -= t
    counts = [0]*(n+1)

    def visit(can_add, uncovered, size):
        count = 1
        if not uncovered:
            counts[size] += 1
        while can_add:
            t = can_add & -can_add
            can_add -= t
            delete = comparable[t.bit_length()-1]
            count += visit(can_add & ~delete, uncovered & ~delete, size+1)
        return count

    full = (1 << len(word))-1
    count = visit(full, full, 0)
    assert [i for i, x in enumerate(counts) if x] == [n//2-1]
    return count, sum(counts)


def check_visits(n, word):
    assert len(word) == n*(n-1)//2-1
    partner = list(range(n))
    seen = [{j} for j in range(n)]
    for a, b in word:
        partner[a], partner[b] = partner[b], partner[a]
        for i in (a, b):
            assert partner[i] not in seen[i]
            seen[i].add(partner[i])
    assert all(len(s) == n for s in seen[:-1])
    assert set(range(n))-seen[-1] == {n-2, partner[n-2]}
    assert len(seen[-1]) == n-2


def boundary(n, word):
    # Complete list of ideals for small orders only.
    past = [0]*n
    ideals = [0]
    for j, (a, b) in enumerate(word):
        p = past[a] | past[b]
        ideals += [v | (1 << j) for v in ideals if v & p == p]
        past[a] = past[b] = p | (1 << j)
    masks = [sum(1 << i for i, h in enumerate(past) if v & h == h)
             for v in ideals]
    return [sum(m & t == t for m in masks) for t in range(1 << n)]


def bridge(m):
    x = boundary(m, xor_word(m))
    y = boundary(m, short_word(m))
    assert y == boundary(m, short_word(m)[::-1])
    a, b = 1 << (m-2), 1 << (m-1)
    u = [0, a, a, a | b]
    v = [0, b, a | b, a | b]

    def choices(s, j):
        return x[s | u[j]] * y[s | v[j]]

    return sum(choices(s, j)*choices(a-1-s, 3-j)
               for s in range(a) for j in range(4))


def main():
    x = {2: 2, 4: 10, 8: 268}
    y = {4: 6, 8: 168}
    m = 8
    while m < 4096:
        x[2*m] = 3*x[m]**2-2*x[m//2]**4
        y[2*m] = 3*x[m]*y[m]-2*x[m//2]**3*y[m//2]
        m *= 2
    for n in (4, 8, 16, 32, 64, 128):
        word = short_word(n)
        check_visits(n, word)
        if n <= 16:
            count, fronts = direct(n, word)
            assert count == y[n]
            if n >= 8:
                assert count == bridge(n//2)
            print(n, 'swaps', len(word), 'ideals', count,
                  'frontier size', n//2-1, 'number of frontiers', fronts)
        else:
            print(n, 'swaps', len(word), 'ideals by recurrence', y[n])
    a = Fraction(y[m], x[m])
    b = Fraction(y[m//2], x[m//2])
    assert Fraction('0.62991597125') < a < a + (a-b)/7 < Fraction('0.62991597127')
    print('Limit lies between 0.62991597125 and 0.62991597127.')


if __name__ == '__main__':
    main()
