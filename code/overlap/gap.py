"""Independent ideal counts for the second-value construction.
After deleting the first XOR swap, person 0 on each side is part of
one of the two absent pairs. Record events on both actual trajectories.
No numerical assumption on arbitrary histories is used in this test.
"""
from functools import lru_cache

def indices(mask):
    while mask:
        x = mask & -mask
        yield x.bit_length() - 1
        mask -= x

def verify(n, I, D):
    m = n // 2
    women = list(range(n))
    women[0],women[1] = 1,0
    paths = [[],[]]
    pred, word = [], []
    last = [0]*n
    support = set(enumerate(women))
    for r in range(1,n):
        for a in range(n):
            b = a ^ r ^ (r-1)
            if b<a or (r==1 and a==0):
                continue
            h = len(word)
            word.append((r,a,b))
            pred.append((1<<h) | last[a] | last[b])
            last[a] = last[b] = pred[-1]
            if 0 in (a,b):
                paths[0].append(h)
            if 0 in (women[a], women[b]):
                paths[1].append(h)
            women[a], women[b] = women[b], women[a]
            for c in (a,b):
                assert (c,women[c]) not in support
                support.add((c,women[c]))
    assert len(support)==n*n-2 and (0,0) not in support
    succ = [0]*len(word)
    for j,mask in enumerate(pred):
        for i in indices(mask):
            succ[i] |= 1<<j
    @lru_cache(None)
    def ideals(mask):
        if not mask:
            return 1
        i=max(indices(mask),key=lambda k:(mask&pred[k]).bit_count()*(mask&succ[k]).bit_count())
        return ideals(mask&~pred[i])+ideals(mask&~succ[i])
    full=(1<<len(word))-1
    def block(i,j):
        return 0 if pred[i]&succ[j] else ideals(full&~(pred[i]|succ[j]))
    A,B=paths
    assert ideals(full)==I[n]-D[n]
    counts=[block(i,j) for u,v in [(A,B),(B,A)] for i in u for j in v]
    loss=block(A[-1],next(j for j in B if word[j][0]>m))
    assert min(c for c in counts if c) == loss == D[m]**2
    print(n, 'deletion', ideals(full), 'least positive loss', loss,
          'remainder', ideals(full)-loss)

I={1:1,2:2}
D={1:1,2:1}
for n in (4,8,16):
    I[n]=3*I[n//2]**2-2*I[n//4]**4
    D[n]=I[n//2]*D[n//2]
    verify(n,I,D)
