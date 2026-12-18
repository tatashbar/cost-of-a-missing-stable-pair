"""All amounts are in units of 10^-15. The continuation uses exact fractions."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from fractions import Fraction as Q
from itertools import accumulate
from pathlib import Path
from envelope import envelopes

if not __debug__:raise RuntimeError('Run without -O.')
unit=10**15
root=Path(__file__).resolve().parent
lines=(root/'weights.txt').read_text().splitlines()
V,C,K,D=map(int,lines[1].split()[1:])
h,g,b,r,k=([0] for _ in range(5))
for i,line in enumerate(lines[3:],1):
    row=list(map(int,line.split()))
    assert row[0]==i and len(row)==6
    for col,z in zip((h,g,b,r,k),row[1:]):col.append(z)
N=len(h)-1
M=4*N
assert 8<=K<=D<N and N>=50 and C>0
for i in range(N+1,M+1):
    h.append(Q(C,i*(i-1)))
    g.append(h[i]/2)
    b.append((Q('.414')*i-Q('.23'))*h[i])
G=list(accumulate(g))
mu,nu,big=g.copy(),[0]+g[:-1],[0]*(M+1)
roles,phi,steps,cost={},{},{},{}
for line in (root/'accounts.txt').read_text().splitlines():
    if not line or line.startswith('#'):continue
    tag,*rest=line.split()
    i,*v=map(int,rest)
    if tag=='line':
        assert 1<=i<=K and len(v)==7 and ('P',i) not in roles
        mu[i],nu[i],*z,big[i]=v
        for q,y in zip('PCOI',z):roles[q,i]=y
    elif tag=='phi':
        assert 5<=i<=K and len(v)==i-1 and (i,1) not in phi
        for j,y in enumerate(v,1):phi[i,j]=y
    elif tag=='cost':
        assert K<i<=28 and len(v)==i-1 and (1,i) not in cost
        for j,y in enumerate(v,1):cost[j,i]=y
    else: raise ValueError(tag)
ZMAX=32
pending={}
for line in (root/'credits.txt').read_text().splitlines():
    if not line or line.startswith('#'):continue
    t,y,x=map(int,line.split())
    assert 2<=t<=K and t<y<=ZMAX and (t,y) not in pending
    pending[t,y]=x
from functools import lru_cache
@lru_cache(None)
def debit(i,s):
    if s<=28:return cost[i,s]
    return Q(max(G[s//2-1]+G[(s+1)//2-1],G[s-2]),2)
@lru_cache(None)
def large(i,t,y=0):
    assert 1<=i<=t<=K and y<=ZMAX
    return (min((s-max(i+1,4))*h[i]+G[i-1]-b[i]-
                debit(i,s)
                for s in range(max(K+1,y),ZMAX+1))
            -g[i]*(t+1-max(4,i+1)))
assert len(roles)==4*K
top=1000*10**10
d2=0
W0=20*10**12
dx=0
def R(i,s):
    return r[i]*max(0,s-k[i]) if K<=i<=N else 0
def role(q,d):return roles[q,min(d,K)]
def need(q,d):
    if d==1:return 0
    if q in 'PCO':return role(q,d)+(W0 if q=='O' else 0)
    if q=='T':return role('O',d)-120*10**12
    if q=='D':return role('I',d)-allowance(d)
    if q=='F':return 0
    return role('I',d)-{'L5':13750 if d==3 else 16050 if d==4 else 17050 if d==5 else 17250,'L':14000 if d==3 else 16300 if d==4 else 17300 if d==5 else 18000,'S':0}[q]*10**10
boost,adjust,E,X=envelopes(K,D,h,g,b,r,k,G,big,debit)
H=list(accumulate((i+1)*h[i]+b[i] for i in range(M+1)))
for i in range(K,D+1):H[i]+=boost(i)
def credit(t,y):
    if t<=K:
        return pending[t,min(y,ZMAX)] if t>=2 and y>t else 0
    return R(t,y)+R(t-1,y-1)+g[t]*max(0,y-t-1)+g[t-1]*max(0,y-t-2)+adjust(t,y)
from ast import literal_eval
five={}
for line in (root/'five.txt').read_text().splitlines():
    if not line or line.startswith('#'):continue
    key,x=line.rsplit(' ',1)
    key=literal_eval(key)
    assert key not in five
    five[key]=int(x)
double=20244*10**10
six={}
for line in (root/'six.txt').read_text().splitlines():
    if not line or line.startswith('#'):continue
    key,x=line.rsplit(' ',1)
    key=literal_eval(key)
    assert key not in six
    six[key]=int(x)

def allowance(d):
    return double if d<=3 else (2480 if d==4 else 2640 if d==5 else 2730)*10**11
