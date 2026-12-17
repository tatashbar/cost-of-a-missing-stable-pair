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
roles,phi,steps={},{},{}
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
    else:
        assert tag=='step' and 1<=i<=5
        s,t=v
        assert 5<=s<=K+1 and t>=0 and (i,s) not in steps
        steps[i,s]=t
assert len(roles)==4*K
top=1575*10**10
d2=13*10**13
def R(i,s):
    if i<=0 or i>N:return 0
    inc=sum(steps.get((i,j),0) for j in range(5,min(s,K+1)+1)) if i<=5 else 0
    return inc+r[i]*max(0,s-k[i])
def role(q,d):return roles[q,min(d,K)]
def need(q,d):
    if d==1:return 0
    if q in 'PCO':return role(q,d)+((d2 if d==2 else 0)+V if q=='O' else 0)
    if q=='T':return role('O',d)
    if q=='D':return role('I',d)-double
    return role('I',d)-{'L':120 if d==3 else 133,'F':117,'S':0}[q]*10**12
boost,adjust,E,X=envelopes(K,D,h,g,b,r,k,G,big)
H=list(accumulate((i+1)*h[i]+b[i] for i in range(M+1)))
for i in range(K,D+1):H[i]+=boost(i)
def credit(t,y):
    return (R(t,y)+R(t-1,y-1)+mu[t]*max(0,y-t-1)+nu[t]*max(0,y-t-2)
            +d2*(t==2 and y>=5)+adjust(t,y))
from ast import literal_eval
five={}
for line in (root/'five.txt').read_text().splitlines():
    if not line or line.startswith('#'):continue
    key,x=line.rsplit(' ',1)
    key=literal_eval(key)
    assert key not in five
    five[key]=int(x)
double=20265*10**10
