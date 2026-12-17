"""Can a block on two mark slots and one spare replace seven marks?"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # lets python -I find five.py
from five import swap_cycle,start
from itertools import permutations
from collections import Counter
assert __debug__
cycles=[c for n in (2,3) for c in permutations(range(5),n) if c[0]==min(c)]
pairs=[(a,b)for a in cycles for b in cycles if a[0]<b[0] and set(a).isdisjoint(b)]
counts=Counter()
def check(state,marks,cost,slack):
    counts[cost]+=1
    assert cost<7
    for i in range(2):
        for a in cycles:
            if len(a)-2>slack or not set(a).isdisjoint(marks[1-i]):continue
            new=swap_cycle(state,a)
            if new:check(new,(a,marks[1-i]),cost+1,slack-len(a)+2)
    anc=[sum(1<<i for i in range(2) if x in marks[i]) for x in range(5)]
    def pair(cur,an,left):
        for a,b in pairs:
            if len(a)+len(b)-4>left:continue
            if not all(any(an[y]&bit for y in c) for c in (a,b)for bit in (1,2)):continue
            nxt=swap_cycle(cur,a)
            if nxt:nxt=swap_cycle(nxt,b)
            if nxt:check(nxt,(a,b),cost+2,left-len(a)-len(b)+4)
    pair(state,anc,slack)
    if slack==2:
        for c in cycles:
            if len(c)!=2:continue
            nxt=swap_cycle(state,c)
            if nxt:
                an=anc.copy()
                a,b=c
                an[a]=an[b]=an[a]|an[b]
                pair(nxt,an,0)
for marks in [((0,1),(2,3)),((0,1),(2,3,4))]:
    check(start(5,marks),marks,0,6-sum(map(len,marks)))
print('Two mark slots and one spare, prefixes by weight',dict(sorted(counts.items())))
