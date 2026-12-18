"""Separation with arbitrary interspersed exchanges. Standard library only."""
from functools import cache
assert __debug__

def candidates(L):
    def extend(r):
        k=len(r)
        if k==L:
            yield r
            return
        for x in range(max(k+3,r[-1] if k else 0),16-L+k-1):
            a=r+(x,)
            if all(2+sum(a[:i+1])+sum(max(0,2*v-y) for y in a[i+1:])<=v*(v-1)
                   for i,v in enumerate(a)):
                yield from extend(a)
    return list(extend(()))

for L in [10,9]:
    A=candidates(L)
    P=[(a,b) for a in A for b in A if all(x+y<=16 for x,y in zip(a,b[::-1]))]
    print('layers',L,'vectors',len(A),'pairs',len(P),*P)
    v=(4,4,6,8,8,8,10,12,12)
    assert P==([] if L==10 else [(v,v)])

def verify(layers,swaps=False):
    L=len(layers)-2
    assert len(layers[0])==len(layers[-1])==1
    partner=list(range(16))
    visits=[{x} for x in range(16)]
    last=[0]*16
    pre=[]
    for t,layer in enumerate(layers):
        men=[i for c in layer for i in c]
        assert len(set(men))==len(men) and set(men)<=set(range(16))
        if 0<t<L+1:assert len(men)==16
        for c in layer:
            assert len(c)>=2 and (not swaps or len(c)==2)
            z=1<<len(pre)
            for i in c:z|=last[i]
            pre.append(z)
            old=partner.copy()
            for i,j in zip(c,c[1:]+c[:1]):
                assert old[i] not in visits[j]
                partner[j]=old[i]
                visits[j].add(old[i])
                last[j]=z
    assert not (pre[-1]&1)
    @cache
    def ideals(mask):
        if not mask:return 1
        i=mask.bit_length()-1
        return ideals(mask^(1<<i))+ideals(mask&~pre[i])
    m=(1<<len(pre))-1
    counts=[ideals(s) for s in (m,m>>1,m^1,(m>>1)^1)]
    j,a,b,c=counts
    assert j-a-b+c==1
    print('witness',L,'full layers,',len(pre),'events, counts',*counts,'correction',j-a-b+c)

W=[
 [[1,0]],
 [[2,0,3,1]],
 [[1,0],[3,2]],
 [[4,0,2,5,1,3]],
 [[1,0],[6,2,7,3],[5,4]],
 [[2,0,3,1],[6,4,7,5]],
 [[1,0],[3,2],[5,4],[7,6]],
 [[8,0,2,4,6,9,1,3,5,7]],
 [[1,0],[10,2,5,6,11,3,4,7],[9,8]],
 [[2,0,3,1],[5,4],[7,6],[10,8,11,9]],
 []]
verify([a+[[15-i for i in c[::-1]] for c in b] for a,b in zip(W,W[::-1])])

verify([[(0, 1)],
 [(0, 2), (1, 3), (12, 13), (14, 9), (15, 8), (10, 4), (11, 5), (7, 6)],
 [(0, 1), (2, 3), (12, 5), (13, 4), (14, 10), (15, 11), (8, 7), (9, 6)],
 [(0, 4), (1, 5), (2, 6), (3, 7), (12, 13), (14, 11), (15, 10), (8, 9)],
 [(0, 1), (2, 3), (4, 5), (6, 7), (12, 14), (13, 15), (8, 10), (9, 11)],
 [(0, 2), (1, 3), (4, 6), (5, 7), (12, 13), (14, 15), (8, 9), (10, 11)],
 [(0, 1), (2, 7), (3, 6), (4, 5), (12, 8), (13, 9), (14, 10), (15, 11)],
 [(0, 8), (1, 9), (2, 6), (3, 7), (4, 10), (5, 11), (12, 13), (14, 15)],
 [(0, 1), (2, 5), (3, 4), (6, 9), (7, 8), (10, 11), (12, 14), (13, 15)],
 [(12, 13)]],swaps=True)

layers=[a+[[15-i for i in c[::-1]] for c in b] for a,b in zip(W,W[::-1])]
layers=layers[:4]+[[[6,7]]]+layers[4:7]+[[[8,9]]]+layers[7:]
pre=[]
last=[0]*16
partner=list(range(16))
visits=[{x} for x in partner]
for layer in layers:
    for c in layer:
        old=partner.copy()
        z=1<<len(pre)
        for i in c:z|=last[i]
        pre.append(z)
        for i,j in zip(c,c[1:]+c[:1]):
            assert old[i] not in visits[j]
            visits[j].add(old[i])
            partner[j]=old[i]
            last[j]=z
@cache
def polynomial(mask):
    if not mask:return (1,)+(0,)*8
    i=mask.bit_length()-1
    a=polynomial(mask^(1<<i))
    b=polynomial(mask&~pre[i])
    assert b[-1]==0
    return (1,)+tuple(a[k]+b[k-1] for k in range(1,9))
m=(1<<len(pre))-1
polys=[polynomial(u) for u in (m,m>>1,m^1,(m>>1)^1)]
delta=tuple(j-a-b+c for j,a,b,c in zip(*polys))
assert delta==(0,0,1,2,1,0,0,0,0)
print('interspersed example, polynomial correction',delta)
