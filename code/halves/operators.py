"""Cross-check all local suffix operators and placement multiplicities.

For each filter mask enumerate the included operations independently
of the table recurrence. A retained operation forces all its labels into
the domain. An omitted one excludes all its labels from the input
filter, excludes its retired label from the domain, and cannot follow
an included operation sharing a label. Each valid decision contributes
one initial-filter count on the largest remaining domain.
"""
from itertools import permutations,combinations
def direct(n,steps):
    table=[]
    for d in range(1<<n):
        src=[]
        for m in range(1<<len(steps)):
            forbidden=active=0
            ok=True
            for i,(x,b) in enumerate(steps):
                if m>>i & 1:
                    if b&~d:ok=False;break
                    active|=b
                else:
                    if active&b or d&x:ok=False;break
                    forbidden|=b
            if ok:src.append(d&~forbidden)
        table.append(tuple(sorted(src)))
    return table
def update(n,steps):
    q=[(j,)for j in range(1<<n)]
    for x,b in steps:
        q=[tuple(sorted((q[d]if not b&~d else ())+ (q[d&~b]if not d&x else ())))for d in range(1<<n)]
    return q
def placements(n,q):
    from math import comb
    images=set()
    for p in permutations(range(n)):
        z=[sum((1<<i)for i,j in enumerate(p)if m>>j&1)for m in range(1<<n)]
        image=tuple(sorted((z[i],tuple(sorted(z[a]for a in s))) for i,s in enumerate(q)))
        images.add(image)
    return len(images)*comb(8,n)
tests=[
 (3,[(1,3),(0,6)],336),
 (4,[(1,3),(0,6),(0,12)],1680),
 (5,[(1,11),(0,6),(0,24)],3360),
 (6,[(1,3),(8,24),(0,6),(0,48)],10080),
 (5,[(1,3),(0,6),(2,10),(0,24)],6720),
 (5,[(1,3),(0,6),(0,12),(0,24)],6720),
 (5,[(1,3),(0,6),(0,12),(0,18)],6720),
 (4,[(1,3),(0,6),(8,10),(0,6)],None)]
for n,steps,count in tests:
    q=direct(n,steps); assert q==update(n,steps)
    assert max(map(len,q))<=5 and q[-1]==((1<<n)-1,)
    if count:assert placements(n,q)==count
    print('OK',steps,count)
Q=q;L=direct(*tests[1][:2])
assert not Q[12] and Q[6]==(0,0)and L[12]==(0,8)
for i in range(16):
    if i!=6:assert set(Q[i])<=set(L[i])and len(Q[i])==len(set(Q[i]))
    if Q[i] and (i&9)==9:assert i==15
print('Repeated swap mapping verified')
