"""Exercise the two tail estimates. No short history has degree beyond the table."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from account import h,g,credit,unit,N,C,Q
from histories import exhaustive,irving_leather,random_history,History
from random import Random
from functools import lru_cache
from linkcheck import lo,hi
from collections import Counter
if not __debug__: raise RuntimeError('Run without -O.')
counts=Counter()
@lru_cache(None)
def ratio(t,y):
    a,b=Q(2*h[t],unit),Q(h[t]+h[y-1],unit)
    assert a>=b>0
    if a!=b:assert a*(1-hi(-b))>b*(1-lo(-a))
    assert credit(t,y)>=credit(t,y-1)
    if t>9:assert credit(t,y)>=0
def run(n,w):
    f=History(n,w,range(n,2*n))
    r=History(n,tuple(c[::-1] for c in reversed(w)),[p[-1] for p in f.partner[:n]])
    for a in (f,r):
        counts['directions']+=1
        for t in set(a.d):
            for y in set(a.d):
                if 2<=t<y:
                    ratio(t,y)
                    counts['degree pairs']+=1
for n in range(1,5):
    for w in exhaustive(n):run(n,w)
rng=Random(20261217)
for n in range(5,9):
    for i in range(2000):run(n,random_history(n,rng,i%4))
for n in (4,8,16):run(n,irving_leather(n))
print('Both directions of all histories through four, 8000 random and the three Irving-Leather examples.')
print(dict(counts))
# The infinite part requires synthetic degree tests too. A concave quadratic
# is a lower bound for log(1+z) on 0<=z<=1.
for t in [N+1,N+2,512,1000,4096,12345,100000,10**12]:
    for y in sorted({t+1,t+2,2*t,3*t-1,3*t,3*t+1,4*t,8*t,16*t,t*t,10*t*t}):
        z=Q(t*(t-1),(y-1)*(y-2))
        u=z-z*z/2+Q(C,unit*t*(t-1))*max(0,y-t-2)
        assert u**3*t**2>=Q('2.112')**3
        counts['analytic examples']+=1
for t in range(2,N+1):
    for r in range(4,13):
        k=r*N
        for y in (k,k+1,k+N//2,k+N-1,k+N):
            assert credit(t,y)>=credit(t,k)
            assert Q(C,(y-1)*(y-2))>=(Q(C,(k+N-1)*(k+N-2)) if r<12 else 0)
            counts['interval examples']+=1
print('Additional synthetic tests:',counts['analytic examples'],'tail pairs and',counts['interval examples'],'interval samples.')
print('All checks passed.')
