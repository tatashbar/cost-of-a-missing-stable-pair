"""A split history on sixteen men with a four-cycle in the transfer: 190,112 ideals and all 256 pairs.

Usage: python3 -I fourcycle16.py sixteen.txt
On each group {0,...,7} and {8,...,15} take the Irving-Leather word (at step s = 1,...,7 every man i swaps with
i xor s xor (s-1)), then the transfer, then the same word on each group again. With the transfer of the eight swaps
(i, i+8) this is the aligned history with 195,472 ideals. Replacing the two swaps (0,8), (1,9) by the four-cycle
0 <- 9 <- 1 <- 8 <- 0 (each of 0, 8, 1, 9 receives the partner of the man before it) gives a split history whose
transfer sends every partner to the other group. The program checks that no man receives a woman twice and that
every man meets all sixteen women, counts the ideals of both histories, counts the antichains of the aligned history
that contain the swap (1,9), builds the profile of the four-cycle history (men's lists in the order of the history,
women's lists in the reverse order) and compares it with the fourth profile of sixteen.txt.
"""
import sys
assert __debug__


def octet(ix):
    return [(ix[i], ix[j]) for s in range(1, 8) for i in range(8) if i < (j := i ^ s ^ (s - 1))]


def history(four_cycle):
    A, B = list(range(8)), list(range(8, 16))
    center = list(zip(A, B))
    if four_cycle:
        center[:2] = [(0, 8, 1, 9)]
    return octet(A) + octet(B) + center + octet(A) + octet(B)


def analyse(h):
    last = [0] * 16
    pre = []
    men = [[i] for i in range(16)]
    women = [[i] for i in range(16)]
    for e in h:
        z = 1 << len(pre)
        for u in e:
            z |= last[u]
        pre.append(z)
        old = [men[u][-1] for u in e]
        for u, w in zip(e, old[-1:] + old[:-1]):
            assert w not in men[u]
            men[u].append(w)
            women[w].append(u)
            last[u] = z
    assert all(sorted(x) == list(range(16)) for x in men + women)
    memo = {}

    def count(s):
        if not s:
            return 1
        v = memo.get(s)
        if v is None:
            x = s.bit_length() - 1
            v = count(s ^ (1 << x)) + count(s & ~pre[x])
            memo[s] = v
        return v
    full = (1 << len(pre)) - 1
    return count, pre, full, men + [w[::-1] for w in women]


def read(path):
    a = iter(map(int, open(path).read().split()))
    out = []
    while (n := next(a, 0)):
        out.append([[next(a) for _ in range(n)] for _ in range(2 * n)])
    return out


count0, pre0, full0, _ = analyse(history(False))
J0 = count0(full0)
k = history(False).index((1, 9))
above = sum(1 << i for i, v in enumerate(pre0) if v >> k & 1)
through = count0(full0 & ~pre0[k] & ~above)
count1, pre1, full1, rows = analyse(history(True))
J1 = count1(full1)
print('aligned history: ideals', J0, ', antichains through the swap (1,9):', through)
print('four-cycle history: ideals', J1, ', all 256 pairs met')
assert J0 == 195472 and through == 5360 and J1 == 190112 == J0 - through
profiles = read(sys.argv[1])
assert rows == profiles[3]
print('the profile of the four-cycle history is the fourth profile of', sys.argv[1].replace('\\', '/').split('/')[-1])
