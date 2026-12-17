from itertools import permutations
from collections import defaultdict
def data():
    cycles=[c for r in range(2,6) for c in permutations(range(5),r) if c[0]==min(c)]
    logs=defaultdict(set)
    visits=0
    best={}
    def walk(w,seen,supports,latest,counts,words,masks):
        nonlocal visits
        visits+=1
        a,q,b,after=counts[-1]
        m=len(words)
        if a<=4 and m==6:
            assert q>0
        best[a,m]=max(best.get((a,m),0),q)
        if m and not after:
            for t in range(m-1,-1,-1):
                aa,qq,bb,_=counts[t]
                used=0
                for z in masks[t:]:
                    used|=z
                logs[(aa,t,bb,tuple(words[:t]))].add((tuple(x[2][-1] for x in counts[t+1:]),tuple(words[t:]),(used&((1<<aa)-1)).bit_count()))
                if not t or words[t]>> (t-1) & 1:break
        for c in cycles:
            n=a
            prev=0
            sup=0
            group=0
            for i,j in zip(c,c[1:]+c[:1]):
                if i>n or seen[i]>>w[j]&1:break
                if i==n:n+=1
                prev|=latest[i]
                sup|=supports[i]
                group|=1<<i
            else:
                inc=((1<<m)-1)^prev
                if any(z & inc for i,(_,_,_,z) in enumerate(counts[1:]) if inc>>i&1):continue
                nw=w.copy();ns=seen.copy();nl=latest.copy();nt=supports.copy()
                for i,j in zip(c,c[1:]+c[:1]):
                    nw[i]=w[j];ns[i]|=1<<w[j];nl[i]=prev|(1<<m);nt[i]=sup
                walk(nw,ns,nt,nl,counts+[(n,q+inc.bit_count(),b+(sup.bit_count(),),inc)],words+[inc],masks+[group])
    bits=[1<<i for i in range(5)]
    walk(list(range(5)),bits,bits,[0]*5,[(0,0,(),0)],[],[])
    env=set()
    def add(s,w):
        deg=[z.bit_count() for z in w]
        for m in range(len(w)):
            for j in range(m):
                if w[m]>>j&1:deg[j]+=1
        env.add(tuple(sorted(zip(s,deg))))

    for (a,t,b,w), options in logs.items():
        for l,u,i in options:
            add(b+l,w+u)
            for m,z,j in options:
                if i+j>a:continue
                add(b+l+m,w+u+tuple(p+((1<<len(l))-1<<t) for p in z))
    frontier=[]
    high=0
    pts=sorted((sum(d for _,d in p)//2,sum(6-i for i,_ in p)) for p in env)
    for q in sorted(set(q for q,b in pts)):
        b=max(b for z,b in pts if z==q)
        if b>high:
            frontier.append((q,b));high=b
    return frontier,best,visits,env
