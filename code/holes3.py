"""Recover the walks opposite a fixed XOR side in the short intervals of the proof."""
from itertools import combinations
from collections import Counter


def run(width, first, last, holes):
    rows = [[i ^ r for r in range(last,first-1,-1)
             if (i,r) not in holes] for i in range(width)]
    if len({row[0] for row in rows}) < width:
        return "bad end"
    owner = [i ^ first for i in range(width)]
    moves = [[first] for _ in range(width)]
    for row in rows:
        row.pop()
    while any(rows):
        seen = set()
        for i in range(width):
            walk = []
            while rows[i] and i not in seen:
                seen.add(i)
                walk.append(i)
                i = owner[rows[i][-1]]
            if i in walk:
                cycle = walk[walk.index(i):]
                assert len(cycle) >= 2
                for x in cycle:
                    y = rows[x].pop()
                    owner[y] = x
                    moves[y].append(x ^ y)
                break
        else:
            return "stuck"
    if any(t != sorted(t) for t in moves):
        return "inversion"
    return "ordered"


def test(start, r, terminal):
    last = start+r+(not terminal)
    width = 1 << last.bit_length()
    choices = [(i,p) for p in range(start+1,start+r+1)
               for i in range(width)]
    c = Counter()
    for size in range(4):
        for H in combinations(choices,size):
            out = run(width,start,last,H)
            c[out] += 1
            assert out != "inversion"
            if not terminal and size == 1:
                assert out == "ordered"
    print("end" if terminal else "internal", start,r,width,
          sum(c.values()), c["bad end"],c["stuck"],c["ordered"])
    return c


if __name__ == "__main__":
    totals = Counter()
    print("type start run width tested bad-end stuck ordered")
    for r in (1,2,3):
        for start in range(4):
            totals.update(test(start,r,False))
        totals.update(test(3-r,r,True))
    print("total",sum(totals.values()),"complete",totals["ordered"])
    # A completed walk at four with a genuinely out-of-order opposite side.
    H = {(0,1),(1,1),(2,1),(1,2)}
    assert run(4,0,3,H) == "inversion"
    print("four-hole inversion verified")
