"""Tail reserves for complete swap histories. Uses the threshold tests of reserve.py."""
from functools import cache
from reserve import transitions

@cache
def get(n,w,t):
    """Upper bounds for the sum of 2*m_j minus active populations through t."""
    if t==0 or n<2:
        return (0,)
    prev=get(n,w,t-1)
    fewer=get(n-1,w,t)
    bounds=[]
    best=0
    for x,states in enumerate(transitions(n,w,t)):
        # If not all n lines are used, the smaller-population calculation applies.
        best=max(best,fewer[min(x,len(fewer)-1)])
        for _,b,_ in states:
            # Otherwise the last term is exactly 2*x-n.
            best=max(best,prev[min(b,len(prev)-1)]+2*x-n)
        bounds.append(best)
    return tuple(bounds)

def value(n,w,r,j):
    return n*((r-1)*j-r*(r+1)//2+1)-get(n,w,j-1)[-1]

def best(n,w,r):
    return max((value(n,w,r,j),-j) for j in range(1,n+1))

def local():
    """For a four-position window, check every active population in the link."""
    r=3
    v,j=best(11,5,r)
    assert 2*v==72
    coeff=[-7,-15,-8,-52]
    for q in [0]+list(range(2,12)):
        a,minus_t=best(q,min(5,q//2),r) if q else (0,0)
        z=(q+1)//2
        assert 2*a+(r-1)*z*(11-q)>=2*v+coeff[0]*(11-q)
        for d in range(1,r+1):
            loss=d-q*(q-1)//2 if d==r else (r-d)*(z+r+1+2*minus_t)-z+d
            assert coeff[d]<=loss
    return 2*v,coeff
