"""Bound the weighted length of any chain in a small genuine history.

Labels are assigned to the men at first appearance, and the initial
partner of each man is given the same label. New labels in a cycle
are assigned in traversal order starting at the least element.
"""
from itertools import permutations


def certify(q, target):
    n = q - 1
    labels = range(n)
    options = [[] for _ in range(n + 1)]
    for length in range(2, n + 1):
        for cycle in permutations(labels, length):
            if cycle[0] != min(cycle):
                continue
            for used in range(n + 1):
                new = tuple(x for x in cycle if x >= used)
                after = used + len(new)
                if new == tuple(range(used, after)):
                    options[used].append((cycle, after))

    reached = 0
    visits = 0

    def dfs(used, mates, seen, scores, cost):
        nonlocal reached, visits
        visits += 1
        best = max(scores)
        reached = max(reached, best)
        assert best <= target
        # Each future event with t active men contributes one unit for
        # every threshold j from t to n. Before exceeding j, at most
        # (j*(j-1) - cost)//2 further events are possible.
        remaining = sum((j * (j - 1) - cost) // 2
                        for j in range(used, n + 1))
        if best + remaining <= target:
            return
        for cycle, after in options[used]:
            edges = [(v, mates[cycle[i - 1]]) for i, v in enumerate(cycle)]
            if any(seen[x] & (1 << y) for x, y in edges):
                continue
            s = max(scores[x] for x in cycle) + q - after
            next_mates, next_seen, next_scores = mates[:], seen[:], scores[:]
            for x, y in edges:
                next_mates[x] = y
                next_seen[x] |= 1 << y
                next_scores[x] = s
            dfs(after, next_mates, next_seen, next_scores, cost + len(cycle))

    dfs(0, list(labels), [1 << x for x in labels], [0] * n, 0)
    print("q", q, "certified upper bound", target, "visited prefixes", visits,
          "largest score visited", reached)
    return target


if __name__ == "__main__":
    f5 = certify(5, 8)
    certify(6, 16)
    f7 = certify(7, 27)
    a2 = 6 * 30**2
    a3 = (2 * f7 * a2) // (3 * 7 - 16)
    a4 = (f5 * a3) // (4 * 5 - 16)
    total = 1 + 120 + a2 + a3 + a4
    print("Width at most four", [1, 120, a2, a3, a4], "total", total)
    assert total < 190112

