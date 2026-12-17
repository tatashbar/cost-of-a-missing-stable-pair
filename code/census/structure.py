"""Structure of the genuine histories with at least 248 ideals found by layers.cpp and replay.cpp.

Usage: python3 -I structure.py census_replay.out
For every genuine path (lines "real ...") it recounts the ideals and records the sizes of the seven layers and the
events that are not swaps. For 248 ideals with a four-cycle it checks that the four-cycle lies in round 2, 4 or 6,
that its men are the union of two swaps of the previous round and of two swaps of the next round, that before it the
two women of each of these previous swaps have met the same men (over all reorderings of the men within groups),
and that exactly ten antichains contain it, so that replacing it by the two crossing swaps gives 248 + 2 * 10 = 268.
For 248 ideals at cost 54 (27 swaps) it checks that the round with three swaps is the first or the last, and that
adding the swap of the two men idle in that round gives an order with 268 ideals.
For 268 ideals it checks that all layers are perfect, that deleting any swap of the first or the last round leaves
248, and that in rounds 2, 4 and 6 the swaps fall into two blocks of two whose fusion into a four-cycle leaves 248.
Output: value, layer sizes, sizes of the events that are not swaps, number of paths.
"""
import sys
from itertools import combinations, permutations, product
assert __debug__
from collections import Counter
from functools import lru_cache

def bits(s):
    return tuple(j for j in range(8) if s>>j&1)

def choices(parts):
    return (sum(p,()) for p in product(*(permutations(r) for r in parts)))

def group_order(E):
    out=[]
    for e in E:out.extend(bits(e))
    out.extend(bits(255-sum(E)))
    return tuple(out)

def index_groups(E):
    t=0;g=[]
    for e in E:
        h=t+e.bit_count()
        g.append(tuple(range(t,h)))
        t=h
    return tuple(g)

@lru_cache(None)
def predecessors(layerlist):
    # Only used before the singular layer or on all-swap histories
    if not layerlist: return {tuple(1<<i for i in range(8))}
    E=layerlist[-1]
    assert len(E)==4
    W=predecessors(layerlist[:-1])
    if len(layerlist)==1:
        choices_here=[tuple(range(8))]
    else:choices_here=choices(index_groups(layerlist[-2]))
    res=set()
    for pi in choices_here:
        via=tuple(sum((1<<i) if m>>j&1 else 0 for i,j in enumerate(pi)) for m in range(256))
        for x in W:
            now=[via[x[pi[i]]] for i in range(8)]
            for e in E:
                i,j=bits(e)
                if now[j]>>i&1 or now[i]>>j&1:break
            else:
                q=list(range(8))
                for e in E:
                    i,j=bits(e);q[i],q[j]=j,i
                out=group_order(E)
                res.add(tuple(sum(1<<b for b,j in enumerate(out)
                                  if j==i or now[q[i]]>>j&1) for i in out))
    return res

@lru_cache(None)
def inspect(P):
    S=predecessors(P)
    assert S
    for x in S:
        for i in range(0,8,2):
            assert x[i]==x[i+1], (P,x,i)
    return len(S)

def count(E):
    def rec(i,A):
        if i<0:return 1
        e=E[i]
        return rec(i-1,A|e)+(0 if A&e else rec(i-1,A))
    return rec(len(E)-1,0)

def plain(L):
    U=tuple(range(8))
    E=[]
    for G in L:
        E.append(tuple(sum(1<<U[j] for j in bits(e)) for e in G))
        U=tuple(U[i] for i in group_order(G))
    return tuple(E)

def antichains_with(E,target):
    tail=[0]*8
    lower=[]
    for k,e in enumerate(E):
        x=1<<k
        for i in bits(e):x|=tail[i]
        for i in bits(e):tail[i]=x
        lower.append(x)
    v=0
    for k,x in enumerate(lower):
        if not x>>target&1 and not lower[target]>>k&1:v|=1<<k
    def visit(m):
        if not m:return 1
        j=m.bit_length()-1
        return visit(m^(1<<j))+visit(m&~lower[j])
    return visit(v)

def verify(J,L):
    H=plain(L)
    W=sum(H,())
    assert count(W)==J
    assert len(L)==7
    if J==248 and 4 in [e.bit_count() for e in W]:
        k,=[i for i,G in enumerate(L) if len(G)==3]
        assert k in (1,3,5)
        big,=[e for e in L[k] if e.bit_count()==4]
        assert sum((big & (3<<i)) == (3<<i) for i in range(0,8,2))==2
        assert inspect(L[:k])
        tx,=[e for e in H[k] if e.bit_count()==4]
        assert sum(c for c in H[k-1] if c&tx)==tx
        assert sum(c for c in H[k+1] if c&tx)==tx
        assert antichains_with(W,W.index(tx))==10
    if J==248 and all(e.bit_count()==2 for e in W) and len(W)==27:
        k,=[i for i,G in enumerate(H) if len(G)==3]
        assert k in (0,6)
        miss=255-sum(H[k])
        assert miss.bit_count()==2
        G=H[:k]+(H[k]+(miss,),)+H[k+1:]
        assert count(sum(G,()))==268
    if J==268:
        assert all(len(g)==4 for g in H)
        for j in (0,1,2,3,24,25,26,27):
            assert count(W[:j]+W[j+1:])==248
        for k in (1,3,5):
            assert inspect(L[:k])
            blocks=[]
            for a,b in combinations(H[k],2):
                tx=a|b
                if sum(c for c in H[k-1] if c&tx)!=tx:continue
                assert sum(c for c in H[k+1] if c&tx)==tx
                blocks.append(tx)
                middle=tuple(c for c in H[k] if c not in (a,b))+(tx,)
                assert count(sum(H[:k]+(middle,)+H[k+1:],()))==248
            assert len(blocks)==2 and sum(blocks)==255 and not blocks[0]&blocks[1]
T=Counter()
for line in open(sys.argv[1]):
    if not line.startswith('real '):continue
    _,J,*moves=line.split()
    edges=tuple(tuple(int(x) for x in m.split(',')[1:]) for m in moves)
    code=tuple(len(v) for v in edges)
    arity=tuple(sorted(e.bit_count() for m in edges for e in m if e.bit_count()!=2))
    T[int(J),code,arity]+=1
    verify(int(J),edges)
for key in sorted(T):print(*key,T[key])
