from collections import Counter
from functools import lru_cache
@lru_cache(None)
def enum(n):
 U=(1<<n)-1
 def recur(Q,once,twice,groups,last=2):
    yield Q
    def gen(i,S):
        if i==len(groups):
            yield S
        else:
            w=groups[i]&~twice
            while True:
                yield from gen(i+1,S|(groups[i]&~twice&~w))
                if not w:break
                w&=w-1
    for R in gen(0,0):
        if R.bit_count()<last or any(R&x==x for x in Q):continue
        cls=[a for s in groups for a in (s&~R,s&R)if a]
        yield from recur(Q+[R],once|R,twice|(once&R),cls,R.bit_count())
 Z=set()
 for Q in recur([],0,0,[U]):
    forbid=[0]*(U+1)
    for x in Q:
        b=U^x
        while True:
            forbid[b|x]=1
            if not b:break
            b=(b-1)&~x
    key=Counter()
    for i,t in enumerate(forbid):
        if not t:
            q=i.bit_count()
            h=n-q-sum(forbid[i|(1<<j)]for j in range(n))
            key[q,h]+=1
    Z.add(tuple(sorted(key.items())))
 return sorted(Z)
def verify():
    assert __debug__
    rows=[tuple(map(int,line.split()))for line in open("fees21.txt")]
    assert [r[:3]for r in rows]==[(k,a,u) for k in range(3,9)
            for a in range(9-k) for u in range(k+1 if k>=4 else 1)]
    phi={r[:3]:r[3]for r in rows}
    for f in range(9):
        bound=-10**20
        for h in enum(f):
            for L in range(max(3,f),9):
                v=sum(z*phi[L-a,a,u if L-a>=4 else 0]
                    for (a,u),z in h if L-a>=3)
                if 3*L-f<=16:
                    c=Counter()
                    for (a,u),z in h:c[L-a]+=z
                    assert c[7]>=8*c[8]
                    assert c[6]>=5*c[7]-20*c[8]
                    assert c[5]>=2*c[6]-5*c[7]+15*c[8]
                bound=max(bound,v)
                assert v<=0
        print("slots",f,"histograms",len(enum(f)),"largest total",bound)
if __name__=="__main__":verify()
