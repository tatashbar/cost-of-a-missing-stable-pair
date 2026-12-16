"""Direct stability checks. Labels and list positions are zero based."""
from itertools import permutations

def check(modified):
    men = [[i ^ k for k in range(8)] for i in range(8)]
    women = [[j ^ k for k in reversed(range(8))] for j in range(8)]
    if modified:
        for j in (0, 1):
            women[j].append(women[j].pop(0))
    rank = [[row.index(i) for i in range(8)] for row in women]
    count, pairs = 0, set()
    for p in permutations(range(8)):
        inv = [p.index(j) for j in range(8)]
        if any(rank[j][i] < rank[j][inv[j]] for i,w in enumerate(p)
               for j in men[i][:men[i].index(w)]):
            continue
        count += 1
        pairs.update(enumerate(p))
    missing = sorted({(i,j) for i in range(8) for j in range(8)} - pairs)
    print("modified", modified, "stable", count, "pairs", len(pairs), "missing", missing)
    return count, missing

original = check(False)
modified = check(True)
assert original == (268, [])
assert modified == (248, [(6,1),(7,0)])
