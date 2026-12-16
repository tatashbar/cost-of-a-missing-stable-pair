"""Full-support profiles with 250 (n = 8) and 190,648 (n = 16) stable matchings (Section 4.5).

The XOR schedule with positions 1 and 2 interchanged for men 0..7, realized as in the paper.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sm import stable_matchings

EXPECTED = {8: 250, 16: 190648}


def profile(n):
    """Men 0..7 hold i^0, i^2, i^1, i^3, then i^4, ..., i^(n-1); the others follow the XOR order.
    Men rank women in order of holding; each woman ranks the men in reverse order of holding."""
    shift = {i: ([0, 2, 1, 3] + list(range(4, n)) if i < 8 else list(range(n))) for i in range(n)}
    men = [[i ^ x for x in shift[i]] for i in range(n)]
    held = [[None] * n for _ in range(n)]  # held[j][p] = man holding woman j at position p
    for i in range(n):
        for p, x in enumerate(shift[i]):
            held[i ^ x][p] = i
    for j in range(n):
        assert sorted(held[j]) == list(range(n))  # every position is a matching
    women = [list(reversed(held[j])) for j in range(n)]
    return men, women


for n in (8, 16):
    men, women = profile(n)
    c, pairs, _ = stable_matchings(men, women)
    print('n', n, 'stable matchings', c, 'stable pairs', len(pairs))
    assert c == EXPECTED[n] and len(pairs) == n * n
print('passed')
