"""Independent stable-matching enumeration and tests of the exact formula.
Python 3.9 or later. No external packages. Lists are best first.
"""
from itertools import permutations
from random import Random
if not __debug__:
    raise SystemExit('Run with assertions enabled')
def ranks(rows):
    return [[row.index(j) for j in range(len(rows))] for row in rows]
def inv(p):
    return [p.index(j) for j in range(len(p))]
def isstable(p,r,s):
    q=inv(p)
    return all(r[i][j]>=r[i][p[i]] or s[j][i]>=s[j][q[j]]
               for i in range(len(p)) for j in range(len(p)))

def explore(M,W):
    """Gale-Shapley, then all exposed cycles; no use of the group formula.
    From a stable matching, each man points to the husband of his favorite
    woman below his wife who prefers him to her current husband. On a directed
    cycle give each man this woman. Women improve, and a new block would
    contradict the first eligible choice. Given any target weakly worse for
    men, the men still needing to change point inside that set: the target
    wife qualifies, and a pointer leaving the set would block the target.
    Following a cycle there moves toward the target without overshooting.
    """
    n=len(M)
    r,s=ranks(M),ranks(W)
    singles=list(range(n))
    q=[-1]*n
    nxt=[0]*n
    while singles:
        i=singles.pop()
        j=M[i][nxt[i]]
        nxt[i]+=1
        if q[j]<0 or s[j][i]<s[j][q[j]]:
            if q[j]>=0:
                singles.append(q[j])
            q[j]=i
        else:
            singles.append(i)
    first=tuple(inv(q))
    seen={first}
    stack=[first]
    support=[0]*n
    while stack:
        p=stack.pop()
        q=[-1]*n
        for i,j in enumerate(p):
            q[j]=i
            support[i]|=1<<j
        dest=[-1]*n
        for i,j in enumerate(p):
            for w in M[i][r[i][j]+1:]:
                if s[w][i]<s[w][q[w]]:
                    dest[i]=q[w]
                    break
        marked=[-1]*n
        for start in range(n):
            i=start
            while i>=0 and marked[i]==-1:
                marked[i]=start
                i=dest[i]
            if i>=0 and marked[i]==start:
                a=list(p)
                j=i
                while True:
                    a[j]=p[dest[j]]
                    j=dest[j]
                    if j==i:
                        break
                t=tuple(a)
                if t not in seen:
                    seen.add(t)
                    stack.append(t)
    return len(seen),sum(bin(a).count('1') for a in support)

def xor(n,defect=False):
    M=[[i^j for j in range(n)] for i in range(n)]
    W=[row[::-1] for row in M]
    if defect:
        for j in (0,1):
            W[j][0],W[j][1]=W[j][1],W[j][0]
    return M,W

def macro(M,W):
    m=len(M)
    r,s=ranks(M),ranks(W)
    stable=[p for p in permutations(range(m)) if isstable(p,r,s)]
    total=0
    for A in stable:
        q=inv(A)
        for B in stable:
            if any(r[i][A[i]]>r[i][B[i]] for i in range(m)):
                continue
            if any(r[i][j]<r[i][B[i]] and s[j][i]<s[j][q[j]]
                   for i in range(m) for j in range(m)):
                continue
            unused=set(range(m))
            wt=1
            while unused:
                i=min(unused)
                a=0
                while i in unused:
                    unused.remove(i)
                    a+=1
                    i=q[B[i]]
                wt*=10 if a==1 else 2*4**a+8*2**a+4
            total+=wt
    F,G=[],[]
    switch={}
    for j in range(m):
        old=[i for i in W[j][::-1] if any(p[i]==j for p in stable)]
        for i in range(m):
            switch[i,j]=3 if i in old and old.index(i)%2 else 0
    for i in range(m):
        for u in range(4):
            F.append([4*j+(u^v^switch[i,j]) for j in M[i] for v in range(4)])
    for j in range(m):
        for v in range(4):
            G.append([4*i+(v^u^switch[i,j]) for i in W[j] for u in reversed(range(4))])
    return total,F,G

if __name__=='__main__':
    for n,I,D in ((4,10,2),(8,268,20),(16,195472,5360)):
        for hole in (False,True):
            result=explore(*xor(n,hole))
            print('XOR',n,'terminal edit',hole,'matchings and pairs',*result,flush=True)
            assert result==(I-hole*D,n*n-2*hole)
    # A single a-cycle with only two stable assignments at the group level.
    for a in (2,3,4):
        M=[[i,(i+1)%a]+[(i+k)%a for k in range(2,a)] for i in range(a)]
        W=[[(j-1)%a,j]+[(j+k)%a for k in range(1,a-1)] for j in range(a)]
        z,F,G=macro(M,W)
        assert z==2*10**a+2*4**a+8*2**a+4
        assert explore(F,G)[0]==z
        print('group cycle',a,'attained',z,flush=True)
    rand=Random(261203118)
    for m in (2,3,4):
        for trial in range(10):
            M,W=([[*rand.sample(range(m),m)] for _ in range(m)] for _ in range(2))
            z,F,G=macro(M,W)
            assert explore(F,G)[0]==z
            for lists in (F,G):
                for row in lists:
                    for h in range(0,4*m,4):
                        row[h:h+4]=rand.sample(row[h:h+4],4)
            assert explore(F,G)[0]<=z
    print('30 further group profiles and randomized internal orders verified')
    print('PASS')
