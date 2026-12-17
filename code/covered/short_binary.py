"""Order-convex sets of binary gates on three slots have at most four gates.

Runs all direct binary gates from three marks (six men), forbidding repeated partnerships, and
asserts that no fifth gate can occur.
"""
from itertools import combinations


def check(n, target):
    counts = [0] * (1 + len(target))

    def visit(marks, mate, seen, masks, depth):
        counts[depth] += 1
        if depth == len(target):
            raise AssertionError((n, target, marks))
        for i, j in combinations(range(n), 2):
            union = masks[i] | masks[j]
            if target[depth] and union.bit_count() != target[depth]:
                continue
            a, b = marks[i]
            c, d = marks[j]
            for first, second in [((a, c), (b, d)), ((a, d), (b, c))]:
                now = mate.copy()
                used = seen.copy()
                for x, y in [first, second]:
                    if used[x] >> now[y] & 1 or used[y] >> now[x] & 1:
                        break
                    now[x], now[y] = now[y], now[x]
                    used[x] |= 1 << now[x]
                    used[y] |= 1 << now[y]
                else:
                    fresh = marks.copy()
                    fresh[i], fresh[j] = first, second
                    updated = masks.copy()
                    updated[i] = updated[j] = union
                    visit(fresh, now, used, updated, depth + 1)

    visit([(2*i, 2*i+1) for i in range(n)], list(range(2*n)),
          [3 << (i - i % 2) for i in range(2*n)], [1 << i for i in range(n)], 0)
    assert counts[-1]==0
    if n==3: assert counts==[1,6,30,48,72,0]
    print(n, target, counts)


check(3, [0]*5)
print('three slots: at most four gates')
