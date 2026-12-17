"""Independent line losses supplementing the two-largest-sizes estimate."""
from math import comb
from functools import lru_cache

def C(n):
    return comb(n,2)

@lru_cache(None)
def early(n,w,t):
    def search(n,l,q,k):
        if l==0:
            left=[t-u for u in q]
            return sum(q)+max(0,min(sum(left)//2,sum(left)-max(left)))
        return max(search(n-a,l-1,q+[min(t,2 if a==3 else (5 if k==w and a==4 else C(a)))],k) for a in range(2,n-2*(l-1)+1))
    return min(C(n),max(search(n,l,[],l) for l in range(1,min(w,n//2)+1)))

