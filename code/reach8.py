# Doubled class, eight wires = four slots x two wires.  Rounds t=0..6:
# even t: optional within-slot swaps; t=1,5: slot mask 1; t=3: slot mask 3; each projected swap straight or crossed.
# Four-wire blocks: (slots {0,1} or {2,3}) x (leading positions t=0,2 | trailing t=4,6).
# Check end-to-end reach (every wire's last event lies above some event of every wire) when each
# four-wire block omits at most two optional swaps; also count what fails with three or four omitted.
from itertools import product
W=lambda s,b: 2*s+b
def words():
    for bij in product((0,1),repeat=6):
        for opt in product((0,1),repeat=16):   # opt[pos*4+slot]
            yield bij,opt
def build(bij,opt):
    ev=[]; k=0
    for t in range(7):
        if t%2==0:
            p=t//2
            for s in range(4):
                if opt[p*4+s]: ev.append((W(s,0),W(s,1)))
        else:
            dm=1 if t in (1,5) else 3
            for s in range(4):
                if s < s^dm:
                    c=bij[k]; k+=1
                    for b in (0,1): ev.append((W(s,b),W(s^dm,b^c)))
    return ev
def reach(ev):
    R=[1<<w for w in range(8)]
    for a,b in ev:
        x=R[a]|R[b]; R[a]=R[b]=x
    return all(r==255 for r in R)
def omitted_per_block(opt):
    out=[]
    for (slots,poss) in [((0,1),(0,1)),((2,3),(0,1)),((0,1),(2,3)),((2,3),(2,3))]:
        out.append(sum(1-opt[p*4+s] for p in poss for s in slots))
    return out
from collections import Counter
stat=Counter()
for bij,opt in words():
    om=omitted_per_block(opt); mx=max(om)
    r=reach(build(bij,opt))
    rr=reach(build(bij,opt)[::-1])
    assert r==rr
    stat[(min(mx,3),r)]+=1
for k in sorted(stat): print("max omitted in a four-wire block %s, end-to-end reach %s: %d words"%(k[0] if k[0]<3 else '>=3',k[1],stat[k]))
