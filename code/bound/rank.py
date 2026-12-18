"""Reverse support credit for continuing children and their own parents."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from functools import lru_cache
from account import Q, K, D, N, G, g, E, X, R, credit, large, ZMAX

LCAP, SPREAD, WIDE = 44, 6, 6
assert N >= LCAP + SPREAD and ZMAX >= K+1

# For short lines leaving the prefix before their last change, record
# the minimum residual after paying the target, excluding the last two
# large-support terms. Call this in the prefix recursion of verify.py.
end_min = {}
def remember(t, value):
    end_min[t] = min(value, end_min.get(t, value))

def eligible(t, d):
    return K+2 <= d <= LCAP and 2 <= t <= min(D,d-1)

from account import debit

@lru_cache(None)
def forced(i,s,u):
    # Actual index i, arrival u strictly past the halfway point.
    assert u<=i<s<2*u
    a=debit(i,s)-G[u-1]+min(debit(v,s)-G[v-1] for v in range(1,s-u+1))
    assert a>=0
    return a

def discount(d,s):
    return forced(d-1,s,d-1)

@lru_cache(None)
def terminal(d,s):
    # At s=d the final arrival is d. At s>d this is used only
    # when the final arrival is guaranteed to be at least d-1.
    if d>D:return 0
    m=d if s==d else d-1
    assert d<=s<2*m
    return min([R(d,2*m)+E(d,d,2*m)-E(d,d,0)] +
               [extra(d,d,w)+forced(d,w,u)
                for w in range(max(s,d+1),2*m) for u in range(m,d+1)])

def extra(i,d,s):
    return X(i,s)+R(i,s)+g[i]*max(0,s-d-1)-E(i,d,0)

@lru_cache(None)
def parent(d,s,p):
    assert d<=s<d+SPREAD and d-1<=p<=s
    value=extra(d-1,d,s)
    if d<=D:
        value+=extra(d-2,d,p)
        for i in range(max(K,d-1-WIDE),d-2):
            value+=min(extra(i,d,r) for r in range(i+1,p+1))
    assert value>=0
    if p==d-1:
        value+=discount(d,s)+terminal(d,s)
    elif p==d:
        value+=terminal(d,s) if s==d else min(discount(d,s),terminal(d,s))
    return value

def child(t,s,p):
    if t<=K:
        return end_min[t]+large(t,t,min(s,ZMAX))+large(t-1,t,min(p,ZMAX))
    return sum(R(i,y)+E(i,t,y)-E(i,t,0) for i,y in ((t,s),(t-1,p)))

@lru_cache(None)
def paired(t,d):
    if not eligible(t,d):
        return credit(t,d)
    # At larger supports use no parent refund, only the child's
    # monotone lower bound at the first support omitted from the loop.
    value=child(t,d+SPREAD,d-1)
    for s in range(d,d+SPREAD):
        for p in range(d-1,s+1):
            value=min(value,parent(d,s,p)+child(t,s,p))
    # Either whole strategy is legal. Never add the two amounts.
    return max(credit(t,d),value)
