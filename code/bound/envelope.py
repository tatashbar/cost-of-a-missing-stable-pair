"""Additional degree-specific payments for K<=i<=t<=D.
Arrays may contain Fraction or integer grid units. X and E are in those units.
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from fractions import Fraction
from functools import lru_cache

def envelopes(K,D,h,g,b,r,k,G,big,debit):
    U = 2*D+2
    assert 8<=K<=D<len(h)-1
    for i in range(K,D+1):
        assert 2*(h[i]-g[i]-r[i]) >= g[D+1]
    @lru_cache(None)
    def X(i,s):
        # Available after all withdrawals including the first large support.
        half = debit(i,s)
        amount = (s-i-1)*(h[i]-g[i])+G[i-1]-b[i]-r[i]*max(0,s-k[i])-half
        amount -= big[K] if i==K else 0
        assert amount>=0
        return amount
    @lru_cache(None)
    def E(i,t,y):
        if K<=i<=t<=D:
            return min(X(i,s)+g[i]*max(0,max(s,y)-t-1)
                       for s in range(min(U,max(i+1,y)),U+1))
        return 0
    def boost(t):
        return sum(E(i,t,0) for i in range(K,t+1)) if K<t<=D else 0
    def adjust(t,y):
        change = 0
        for i,s in ((t,y),(t-1,y-1)):
            if K<=i<=t<=D:
                change += E(i,t,s)-E(i,t,0)-g[i]*max(0,s-t-1)
        return change
    return boost,adjust,E,X
