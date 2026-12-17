"""Additional box and auxiliary checks for the fixed search. See Section 13 of the paper."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from verify import *
from account import steps,root
from pathlib import Path
from ast import literal_eval
from envelope import envelopes
dual=Path(__file__).resolve().parent/'dual'
assert (N,K,D,C)==(196,9,39,1418*m)
assert h[1]>=346573591*10**6 and h[N]>=10**9
assert all(-300*m<=role(q,i)<=450*m for q in 'PCOI' for i in range(2,K+1))
for q,lb in zip('PCOI',[-170,-190,-255,-70]):
    assert all(role(q,i)>=lb*m for i in range(2,K+1))
assert all(mu[i]==g[i] and nu[i]==g[i-1] for i in range(8,N+1))
assert all(abs(x)<=650*m for x in five.values())
assert all(j>=max(i+2,5) for i,j in steps)
for s in range(5,K+1):
    vals=[phi[s,u] for u in range(1,s)]
    assert vals==sorted(vals) and vals==[-v for v in vals[::-1]]
for i in range(1,M+1):
    assert pays(2*h[i],H[i]+unit)
for i,x in enumerate(map(int,(dual/'breaks.txt').read_text().split()),1):
    assert k[i]==(max(x,K+1) if i<=5 else x)
with (dual/'mew_5sign.dat').open() as f:
    keys=literal_eval(next(f))
    assert keys.keys()==five.keys()
    a=[None]*len(keys)
    for key,index in keys.items():a[index]=five[key]
    assert all(sum(a[int(v)] for v in line.split())<=0 for line in f)
# Prefix states and the harmless child -> triple row of the numerical search.
states={('-',()):0}
for i in range(1,K+1):
    new={}
    for (q,w),old in states.items():
        p=i+len(w)
        for z in types(q,i,K+1):
            for d in range(i,K+1):
                assert old+big[i]>=need(z,d)+(R(i-1,p) if i==d else 0)
        for s in range(max(p,i+1),K+1):
            pool=w+(i,)*(s-p)
            for u in set(pool):
                rest=list(pool);rest.remove(u)
                val=old+(V if q=='C' and i==2 and s==4 else 0)
                if s>=5:
                    val+=(s-max(4,i+1))*(h[i]-g[i])+G[i-1]-G[u-1]-b[i]+phi[s,u]
                    if q=='F' and i==3 and s==5:val+=top
                if s==5:
                    if (q,i,w,u) not in five:continue
                    val+=five[q,i,w,u]
                zs=['T'] if (i,q,s)==(2,'C',3) else types(q,i,s)
                for z in zs:
                    state=z,tuple(rest)
                    new[state]=min(new.get(state,unit),val)
                    assert new[state]>=-unit
    if i==1:assert new['T',(1,)]==0
    for (z,w),val in new.items():
        s=i+len(w)+1
        rebate=sum(G[i]-G[u-1]-mu[i]-(nu[i] if u<i else 0) for u in w)
        assert val+rebate>=need(z,i)+R(i,s)+R(i-1,s-w.count(i))
    states=new
boost,adjust,E,X=envelopes(K,D,h,g,b,r,k,G,big)
cap=2*D+2
for i in range(K,D+1):
    sb={cap:X(i,cap)}
    for s in range(cap-1,i,-1):sb[s]=min(X(i,s),sb[s+1]+g[i])
    for t in range(i,D+1):
        pb=min(X(i,s) for s in range(i+1,t+2))
        assert min(pb,sb[t+1])==E(i,t,0)
        if i<t-1:continue
        if i==t-1:assert E(i,t,t)==E(i,t,0)
        for z in range(t+1,cap+2):
            assert E(i,t,z)==sb[min(z,cap)]+g[i]*(z-t-1)
print('Additional conditions for feasibility of the fixed search passed.')
