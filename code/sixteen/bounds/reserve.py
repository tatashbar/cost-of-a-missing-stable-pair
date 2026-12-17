"""Bound cumulative past-size counts by coupling every earlier threshold."""
from functools import cache
from math import comb
from edge import early as original

def C(a):
    return comb(a, 2)

def capacity(a):
    return 2 if a == 3 else C(a)

@cache
def pairs(vertices):
    """Maximum pair score allowing parallel edges. Vertices store (slots, incidence, unused)."""
    if len(vertices) < 2:
        return 0
    (a,h,u), *rest = vertices
    best = pairs(tuple(rest))
    for i,(b,k,v) in enumerate(rest):
        if i and rest[i-1] == rest[i]:
            continue
        other = rest[:i] + rest[i+1:]
        for p in range(1,a+1):
            for q in range(1,b+1):
                bound = C(p+q) - max(0,C(p)-u) - max(0,C(q)-v)
                for z in range(1,min(capacity(p+q), bound, h, k)+1):
                    child = other.copy()
                    if a>p and h>z:
                        child.append((a-p,h-z,u))
                    if b>q and k>z:
                        child.append((b-q,k-z,v))
                    best = max(best, z+pairs(tuple(sorted(child))))
    return best

@cache
def partitions(n,l,lo=2):
    if l==1:
        return ((n,),) if n>=lo else ()
    return tuple((a,)+rest for a in range(lo,n//l+1)
                 for rest in partitions(n-a,l-1,a))

@cache
def transitions(n,w,t):
    """List the feasible relaxations (number of maxima, prior count cap, total past floor)."""
    prev=[[] for _ in range(capacity(n)+1)]
    prev[0].append((0,0,0))

    best=0
    for l in range(1,min(w,n//2)+1):
        prior=best
        for sizes in partitions(n,l):
            s=[min(t,5 if a==4 else capacity(a)) for a in sizes]
            h=[t-z for z in s]
            S=sum(s)
            H=sum(h)
            vertices=tuple((a,t-z,C(a)-z) for a,z in zip(sizes,s) if z<t)
            P=pairs(vertices)
            cap=min(S+min(H//2,H-max(h),(H+P)//3), prior+min(s),capacity(n))
            best=max(best,cap)
            for m in range(l,cap+1):
                A=max(2*m-S,3*m-2*S-P)
                if 2*l==n:
                    assert S==l
                    A=max(A,4*m-8*l)
                b=min(m,l*(t-1)+m-A)
                if b>=m-l:
                    prev[m].append((l,b,A))
    return tuple(prev[:best+1])

@cache
def cumulative(n,w,t):
    """Position m bounds the sum of m_i for 1≤i≤t with m_t≤m."""
    if t==0:
        return (0,)
    prev=[cumulative(n,w,j) for j in range(t)]
    values=[]
    best=0
    for m,states in enumerate(transitions(n,w,t)):
        for l,b,A in set(states):
            cap=min(prev[j][min(b,len(prev[j])-1)]+(t-j)*m
                    -max(0,A-l*(j+1)) for j in range(t))
            best=max(best,cap)
        values.append(best)
    return tuple(values)

def overshoot(n,w,T):
    """Bound the sum of the numbers of events with inclusive past sizes j or less, j<T."""
    if T<=1:
        return 0
    if not 4<=n<=16:
        return sum(original(n,w,j) for j in range(T))
    t=min(T-1,16)
    return cumulative(n,w,t)[-1]+sum(original(n,w,j) for j in range(t+1,T))
