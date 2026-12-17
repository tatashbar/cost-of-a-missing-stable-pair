# all 2*16 doubled words at n=4 (two slots, one projected swap, optional swaps at positions 0,1)
from itertools import product
def J(ev):
    E=len(ev); cnt=0
    for mask in range(1<<E):
        ok=True
        for e in range(E):
            if mask>>e&1:
                for w in ev[e]:
                    for f in range(e-1,-1,-1):
                        if w in ev[f]:
                            if not mask>>f&1: ok=False
                            break
        cnt+=ok
    return cnt
res={}
for c,o in product((0,1),product((0,1),repeat=4)):
    ev=[]
    if o[0]: ev.append((0,1))
    if o[1]: ev.append((2,3))
    ev+= [(0,2+c),(1,3-c)]
    if o[2]: ev.append((0,1))
    if o[3]: ev.append((2,3))
    res[(c,o)]=J(ev)
full=[v for (c,o),v in res.items() if all(o)]; deff=[v for (c,o),v in res.items() if not all(o)]
print("n=4 doubled words: full", sorted(set(full)), "with an absent optional swap: max", max(deff))
