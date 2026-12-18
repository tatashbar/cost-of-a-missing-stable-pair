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


v=[2,4,4,6,8,8,8,10,12,12,14]
for i in range(1,7):
    t=v[i]
    assert sum(v[:i+1])+sum(max(2*t-s,0)for s in v[i+1:])==t*(t-1)
print("All six charges are tight.")

def verify(word,counts,swaps=False):
    assert len(word)==(11 if swaps else 12)
    assert len(word[0])==len(word[-1])==1
    last=[0]*16
    pre=[]
    w=list(range(16))
    seen=[{i}for i in w]
    reached=[]
    for k,block in enumerate(word):
        used=set()
        for c in block:
            assert len(c)==len(set(c)) and len(c)>=2 and len(c)%2==0
            assert not swaps or len(c)==2
            used.update(c)
            z=1<<len(pre)
            for i in c:z|=last[i]
            pre.append(z)
            old=w.copy()
            for i,j in zip(c,c[1:]+c[:1]):
                assert old[i] not in seen[j]
                w[j]=old[i]
                seen[j].add(w[j])
                last[j]=z
        if 0<k<len(word)-1:assert used==set(range(16))
        reached.append(sum(x&1 for x in last))
    if not swaps: assert reached[:-1]==v
    assert not pre[-1]&1
    @cache
    def polynomial(mask):
        if not mask:return (1,)+(0,)*8
        i=mask.bit_length()-1
        a=polynomial(mask^(1<<i))
        b=polynomial(mask&~pre[i])
        assert not b[-1]
        return (1,)+tuple(a[k]+b[k-1] for k in range(1,9))
    m=(1<<len(pre))-1
    polys=[polynomial(u) for u in (m,m>>1,m^1,(m>>1)^1)]
    assert tuple(map(sum,polys))==counts
    delta=tuple(j-a-b+c for j,a,b,c in zip(*polys))
    assert delta==(0,0,1,0,0,0,0,0,0)
    print(len(word)-2,"blocks,",len(pre),"events, totals",counts,"correction",delta)

even=[[[1, 0]],
 [[15, 14], [13, 12], [8, 10, 3, 9, 11, 2], [7, 6], [5, 4], [2, 0, 3, 1]],
 [[14, 12, 15, 13], [11, 10], [9, 8], [6, 4, 7, 5], [1, 0], [3, 2]],
 [[15, 14], [8, 11, 12, 4, 9, 10, 13, 5], [7, 6], [4, 0, 2, 5, 1, 3]],
 [[8, 10, 12, 14, 6, 9, 11, 13, 15, 7], [1, 0], [6, 2, 7, 3], [5, 4]],
 [[15, 14], [13, 12], [11, 10], [9, 8], [2, 0, 3, 1], [6, 4, 7, 5]],
 [[14, 12, 15, 13], [10, 8, 11, 9], [1, 0], [3, 2], [5, 4], [7, 6]],
 [[15, 14], [12, 8, 13, 9], [11, 10], [8, 0, 2, 4, 6, 9, 1, 3, 5, 7]],
 [[12, 14, 10, 13, 15, 11], [1, 0], [10, 2, 5, 6, 11, 3, 4, 7], [9, 8]],
 [[15, 14], [13, 12], [2, 0, 3, 1], [5, 4], [7, 6], [10, 8, 11, 9]],
 [[14, 12, 15, 13], [1, 0], [3, 2], [13, 4, 6, 12, 5, 7], [9, 8], [11, 10]],
 [[15, 14]]]
swaps=[[(0, 1)],
 [(14, 12), (15, 13), (10, 11), (9, 5), (8, 4), (6, 3), (7, 2), (0, 2), (1, 3)],
 [(14, 11), (15, 10), (12, 4), (13, 5), (9, 8), (6, 7), (0, 1), (2, 4), (3, 5)],
 [(14, 15), (12, 10), (13, 11), (9, 6), (8, 7), (0, 2), (1, 3), (4, 5)],
 [(14, 12), (15, 13), (10, 9), (11, 8), (6, 7), (0, 1), (2, 4), (3, 5)],
 [(14, 9), (15, 8), (12, 6), (13, 7), (10, 11), (0, 6), (1, 7), (2, 8), (3, 9), (4, 5)],
 [(14, 15), (12, 10), (13, 11), (0, 2), (1, 3), (4, 6), (5, 7), (8, 9)],
 [(14, 12), (15, 13), (10, 11), (0, 1), (2, 4), (3, 5), (6, 8), (7, 9)],
 [(14, 15), (12, 10), (13, 11), (0, 5), (1, 4), (2, 10), (3, 11), (6, 7), (8, 9)],
 [(14, 12), (15, 13), (0, 2), (1, 3), (4, 5), (6, 11), (7, 10), (8, 12), (9, 13)],
 [(14, 15)]]
verify(even,(4068,3838,3838,3609))
verify(swaps,(41649,40204,40204,38760),True)
