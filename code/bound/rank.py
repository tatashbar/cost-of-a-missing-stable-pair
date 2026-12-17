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

def discount(d, s):
    # Each parent at a saturated penultimate step gets its own half.
    q = max(G[s//2-1]+G[(s+1)//2-1], G[s-2])
    return Q(q-G[d-2]-G[s-d],2)

def extra(i, d, s):
    return X(i,s)+R(i,s)+g[i]*max(0,s-d-1)-E(i,d,0)

@lru_cache(None)
def parent(d,s):
    value = extra(d-1,d,s)
    if d<=D:
        for i in range(max(K,d-1-WIDE),d-1):
            value += min(extra(i,d,r) for r in range(i+1,s+1))
    assert value>=0 and discount(d,s)>=0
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
    value = child(t,d+SPREAD,d-1)
    for s in range(d,d+SPREAD):
        value = min(value, parent(d,s)+min(child(t,s,d),
                          child(t,s,d-1)+discount(d,s)))
    # Either whole strategy is legal. Never add the two amounts.
    return max(credit(t,d),value)
