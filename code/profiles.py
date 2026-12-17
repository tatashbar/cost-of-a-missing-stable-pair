"""Produce complete preferences for the order-16 examples, most preferred first."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # lets python -I find the modules next to this file
from thin import xor_word
from deficits import word


def preferences(n, events):
    men = [[i] for i in range(n)]
    women = [[i] for i in range(n)]
    partner = list(range(n))
    for a, b in events:
        partner[a], partner[b] = partner[b], partner[a]
        for m in (a, b):
            w = partner[m]
            assert w not in men[m] and m not in women[w]
            men[m].append(w)
            women[w].insert(0, m)
    for row in men + women:
        row.extend(sorted(set(range(n)) - set(row)))
        assert sorted(row) == list(range(n))
    return men + women


if __name__ == '__main__':
    n = 16
    xor = xor_word(n)
    tests = [('xor', xor), ('terminal', xor[:-1])]
    tests += [('deficit'+str(d), word(n, d)[0]) for d in range(1, 5)]
    for name, sequence in tests:
        print(name, n)
        for ranking in preferences(n, sequence):
            print(*ranking)

    from third import witness
    for size in (8, 16):
        print('twist' + str(size), size)
        for ranking in preferences(size, witness(size)):
            print(*ranking)
