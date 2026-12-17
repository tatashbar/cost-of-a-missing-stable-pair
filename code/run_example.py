"""Direct count for Example 65."""
n = 16
partner = list(range(n))
seen = [{i} for i in range(n)]
start = [(2*i, 2*i+1) for i in range(8)]
groups = [[(0,2)], [(0,4),(2,5)], [(2,1)], [(1,3)],
          [(1,6),(3,7)], [(6,8),(1,9)], [(8,5),(6,2)]]
word = start + sum(groups, [])
past = [set() for _ in range(n)]
ideals = [set()]
pred = []
for j, (a, b) in enumerate(word):
    partner[a], partner[b] = partner[b], partner[a]
    for man in (a, b):
        assert partner[man] not in seen[man]
        seen[man].add(partner[man])
    below = past[a] | past[b]
    pred.append(below)
    ideals += [I | {j} for I in ideals if I >= below]
    past[a] = past[b] = below | {j}

frontiers = []
for I in ideals:
    A = I - set().union(*(pred[j] for j in I))
    if all(j in I or A & pred[j] for j in range(len(word))):
        frontiers.append((I, A))
frontiers.sort(key=lambda pair: len(pair[0]))
assert all(x[0] < y[0] for x, y in zip(frontiers, frontiers[1:]))
assert [len(A) for _, A in frontiers] == [8,7,7,7,7,7,7,8]
assert all(u in pred[v] for u, v in [(8,10), (12,15)])

assert len(ideals) == 928
for _, A in frontiers:
    missing = set(range(n)) - {a for j in A for a in word[j]}
    print('frontier', len(A), 'idle men', sorted(missing))
print('ideals', len(ideals))
