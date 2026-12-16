"""Exhaust the possible intervening cycles in the four-label donor lemma.
Man i starts at woman i. Fix A=(0,1), B=(0,2). Man 2 is the child.
At C man 2 moves again and receives woman 3 instead of woman 0.
An event below C can be run after B, since the two-swap past is a downset.
"""
from itertools import permutations
from collections import Counter
cycles=[c for n in (2,3,4) for c in permutations(range(4),n) if c[0]==min(c)]
def step(state,c):
    m,seen=state
    r=list(m)
    t=seen.copy()
    for i,j in zip(c,c[1:]+c[:1]):
        if (i,m[j]) in seen:return None
        t.add((i,m[j]))
        r[i]=m[j]
    return tuple(r),t
def insist(b):
    if not b:raise ArithmeticError('local claim failed')
initial=(tuple(range(4)),{(i,i) for i in range(4)})
start=step(step(initial,(0,1)),(0,2))
out=Counter()
def visit(state,word):
    for c in cycles:
        nxt=step(state,c)
        if nxt is None:continue
        if 2 not in c:
            visit(nxt,word+(c,))
            continue
        out['possible second events']+=1
        if nxt[0][2]==3:
            out['child leaves old label unmet']+=1
            insist(not word and 3 in c and nxt[0][3]==1)
            insist(all((i,1) in nxt[1] for i in range(4)))
            insist(not any(3 in d and step(nxt,d) for d in cycles))
        else:
            insist(nxt[0][2]==0)
visit(start,())
insist(out['child leaves old label unmet']>0)
print(dict(out))
