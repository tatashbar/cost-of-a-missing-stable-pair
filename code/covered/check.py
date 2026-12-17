"""Local arithmetic for histories in which every event lies in a full cut and every gate is binary.

Checks the inequalities of the lemmas on three-block and four-block changes, the five values of the
frame bound Phi at 56 gates, the deletion cost 3360 and the resulting bound 203,329, and counts the
antichains of the gate order of the Irving-Leather history on sixteen men (195,472 ideals).
"""
from itertools import product, combinations
from math import prod
from collections import Counter
assert __debug__
for a,b in product((1,2),repeat=2):
    assert a*b<=a+b
for a,b,c in product((1,2),repeat=3):
    assert 108*a*b*c<=72*(a+b+c)+min(180*a*b,108*(a+c))
for h in product((1,2),repeat=4):
    cost=81*prod(h)-72*sum(h)
    assert cost<=180*min(i*j for i,j in combinations(h,2))
    if cost>0:
        assert sorted(h) in [[1,2,2,2],[2]*4]
        assert cost<=4*27*min(map(prod,combinations(h,3)))
        assert cost<=2*27*min(map(prod,combinations(h,3)))+8*27*min(h)
# Label a slot by the index of its even man. A move to the next round
# crosses two inputs into two outputs, which receive the same gate past.
def pairs(r):
    return [{2*i,(2*i)^r^(r-1)} for i in range(8)]
past=[]
latest=[0]*8
layers=[]
for r in range(1,15):
    old,new=pairs(r),pairs(r+1)
    assert set.union(*old)==set.union(*new)==set(range(16))
    layer=[]
    for i in range(8):
        affected=[j for j in range(8) if old[i]&new[j]]
        assert len(affected)==2 and i in affected
        j=next(k for k in affected if k!=i)
        assert old[i]|old[j]==new[i]|new[j] and len(old[j]&new[i])==1
        if i<j:
            layer.append((i,j))
            latest[i]=latest[j]=latest[i]|latest[j]|(1<<len(past))
            past.append(latest[i])
    layers.append(layer)
assert layers[0]==layers[1] and len(layers[0])==4
assert len(past)==56
hist=Counter()
def visit(mask,k):
    hist[k]+=1
    while mask:
        i=mask.bit_length()-1
        mask^=1<<i
        visit(mask&~past[i],k+1)
visit((1<<56)-1,0)
assert hist==Counter(dict(enumerate([1,56,456,800,400])))
assert sum(a*3**k*2**(8-2*k)for k,a in hist.items())==195472
print('Gate antichain counts of the Irving-Leather history', list(map(hist.get,range(5))))
print('Irving-Leather history: 195472 ideals')

def first_frame(a,z):
    k=sum(a)
    p,t=[sum(map(prod,combinations(a,r))) for r in [2,3]]
    return 256+192*z+360*(10*(z-k)+p)-216*p+108*t+81*prod(a)+72*(z-k)
initial=[first_frame([1]*q+[2]*(4-q),56)for q in range(5)]
assert initial==[195472,196336,198100,200494,203329]
for a in product((1,2),repeat=4):
    assert first_frame(list(a),57)-first_frame(list(a),56)==3864
    assert first_frame(list(a),56)<=3864*56-13055
assert 192+144*10+108*16==3360
assert initial[-1]==3864*56-13055==203329
assert max(max(256+3360*z,3864*z-13055) for z in range(57))==203329
print('Phi at 56 gates, ordered by the number of blocks of length one',initial)
print('Bound for histories covered by full cuts: 203329')
