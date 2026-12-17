"""Stronger bounds on the last support mask on five physical tracks."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # lets python -I find five.py
from five import start,swap_cycle
from itertools import permutations
from functools import reduce
from operator import or_
from collections import Counter
assert __debug__
cycles=[c for n in range(2,6)for c in permutations(range(5),n) if c[0]==min(c)]
pairs=[(a,b)for a in cycles for b in cycles if a[0]<b[0] and set(a).isdisjoint(b)]
counts=Counter()
def one(state,old,union,weight,full,extra):
    counts[weight]+=1
    assert full<=7
    for c in cycles:
        if len(c)>extra+2 or union.isdisjoint(c) or set(old).isdisjoint(c):continue
        nxt=swap_cycle(state,c)
        if nxt:
            new=union.union(c)
            one(nxt,c,new,weight+1,full+int(len(new)==5),extra+2-len(c))
# A violation takes at least eight replacements, hence at most two excess changes.
for k in (2,3,4):
    c=tuple(range(k))
    one(start(5,[c]),c,set(c),0,0,4-k)
print('One mark slot on five tracks',dict(sorted(counts.items())))
counts.clear()

def two(state,marks,weight,extra):
    counts[weight]+=1
    assert weight<6
    if weight:
        for i in range(2):
            for c in cycles:
                if len(c)>extra+2 or not set(c).isdisjoint(marks[1-i]):continue
                nxt=swap_cycle(state,c)
                if nxt:two(nxt,(c,marks[1-i]),weight+1,extra+2-len(c))
    ancestry=[sum(1<<i for i in range(2) if x in marks[i]) for x in range(5)]
    def advance(cur,anc,remaining):
        for a,b in pairs:
            if len(a)+len(b)>4+remaining:continue
            if any(reduce(or_,(anc[y] for y in c),0)!=3 for c in (a,b)):continue
            nxt=swap_cycle(cur,a)
            if nxt:nxt=swap_cycle(nxt,b)
            if nxt:two(nxt,(a,b),weight+2,remaining+4-len(a)-len(b))
        for c in cycles:
            if len(c)>remaining:continue
            nxt=swap_cycle(cur,c)
            if nxt:
                z=anc.copy()
                flag=reduce(or_,(anc[y] for y in c))
                for y in c:z[y]=flag
                advance(nxt,z,remaining-len(c))
    advance(state,ancestry,extra)
# First advance changes both slots. Six replacements allow four excess changes.
for marks in [((0,1),(2,3)),((0,1),(2,3,4))]:
    two(start(5,marks),marks,0,8-sum(map(len,marks)))
print('Two mark slots starting with a double advance',dict(sorted(counts.items())))
