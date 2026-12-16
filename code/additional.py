"""Direct check of the one-list example and the two-list profile of Section 4.
Ranks are zero based. The first stable matching set is evaluated directly using
the XOR inequalities. Changed lists are checked by comparing all blocking pairs.
"""
from itertools import permutations
from collections import Counter

def enumerate_profile(mode):
    man = [[i ^ j for j in range(8)] for i in range(8)]
    woman = [[7 - (j ^ i) for i in range(8)] for j in range(8)]
    if mode == 'adjacent':
        man[0][0], man[0][1] = man[0][1], man[0][0]
    if mode == 'two_lists':
        for j in [0, 1]:
            woman[j] = [(r - 1) % 8 for r in woman[j]]
    out = set()
    for p in permutations(range(8)):
        inv = [p.index(j) for j in range(8)]
        if not any(man[i][j] < man[i][p[i]] and woman[j][i] < woman[j][k]
                   for i in range(8) for j,k in enumerate(inv)):
            out.add(p)
    return out

def missing(S):
    return {(i, j) for i in range(8) for j in range(8)} - {
        (i,j) for p in S for i,j in enumerate(p)}

xor = enumerate_profile("original")
adj = enumerate_profile("adjacent")
two = enumerate_profile("two_lists")
assert len(xor) == 268 and not missing(xor)
assert adj == {p for p in xor if p[0] != 0}
assert len(adj) == 248 and missing(adj) == {(0,0),(1,1)}
assert two == {p for p in xor if p[6] != 1}
assert len(two) == 248 and missing(two) == {(6,1),(7,0)}
for name, S in [('XOR',xor), ('adjacent',adj), ('two_lists',two)]:
    print(name,len(S),sorted(missing(S)))
print('XOR partner frequencies for man 0',sorted(Counter(p[0] for p in xor).items()))
