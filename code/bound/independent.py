"""Independent rational verification of a two-fee certificate.

The tail tests use the two-direction argument of Nazeeh Abdul-Hadi,
"Meeting times and an upper bound for the number of stable matchings",
delay/paper.tex at commit a74b35411980e7a84a0ff5a30eed9ea5ec312ae7.
This program checks the modified scalar conditions. The mathematical
claims about the allocation of payments require their own proofs.

Usage: python3 independent.py
Recompute all arrivals at sizes through 202 via suffix minima.
The table has N rows of (h,g,b,r,k), then a row of (V,W,C). All entries
are integer numerators on scale 10**12 except the unscaled integer k.
All comparisons use integers and fractions. No third-party dependencies.
"""
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
from sys import argv
from itertools import accumulate
from math import lcm
target = F('2.586559')
orders = [4,8,16,32,64]
source = Path(__file__).with_name('universal.txt')
rows = source.read_text().strip().splitlines()
N, M = len(rows)-1, 300
den = 10**12
V_num, W_num, C_num = map(int, rows[-1].split())
C=F(C_num,den)
def require(flag, label):
    if not flag:
        raise ArithmeticError(label)
require(N>=4 and M>=2*N+1, 'table sizes')
require(all(len(row.split())==5 for row in rows[:-1]), 'five entries per data row')
require(V_num>=W_num>=0, 'descending nonnegative fees')
require(all(n>=1 for n in orders), 'positive orders')
h, g, b, r, k = [[0]+list(v) for v in zip(*(map(int,line.split()) for line in rows[:-1]))]
# Use a common integer scale for the rational comparisons.
scale = den*2000*lcm(*range(1,M+1))
for v in [h,g,b,r]:
    for i in range(1,N+1): v[i]*=scale//den
for i in range(N+1,M+1):
    step = (scale*C)/(i*(i-1))
    require(step.denominator==1,'tail scale')
    w = step.numerator
    require(w%1000==0,'tail increments')
    h.append(w);g.append(w//2);b.append(w//1000*(414*i-230))
    k.append(k[-1]);r.append(0)
G = list(accumulate(g))
H = list(accumulate((i+1)*x+y for i,(x,y) in enumerate(zip(h,b))))
require(not any(g[1:3]+b[1:4]) and k[1]>=4,'initial')
V = V_num*(scale//den)
W = W_num*(scale//den)
def charge(i,s):
    if s<5 or i>3:
        return 0
    if i==1:
        return (s-1)*V
    if i==2:
        return 2*V+(s-4)*W
    return W
support_count=0
for i in range(1,N+1):
    require(h[i]>=h[i+1]>0 and h[i]>=g[i]>=0 and b[i]>=0, ('monotone',i))
    require(i<3 or g[i]>=g[i+1], ('g',i))
    require(k[i]>=4 and r[i]>=0,('threshold',i))
    slope=charge(i,2*N+3)-charge(i,2*N+2)
    require(2*(h[i]-g[i]-r[i]-slope)>=g[N+1], ('slope',i))

def avail(i,s):
    return (h[i]-g[i])*(s-max(4,i+1))+G[i-1]-b[i]-r[i]*max(0,s-k[i])-charge(i,s)
for s in range(4,2*N+3):
    Z=[0]+[avail(i,s) for i in range(1,s)]
    for i in range(s-2,0,-1):
        Z[i]=min(Z[i],Z[i+1])
    for u in range(1,s//2+1):
        for v in range(u,s-u+1):
            fee=(V if u==1 else W if u==2 else 0) if v>=4 else 0
            require(Z[u]+Z[v]+fee>=G[u-1]+G[v-1],('direct',s,u,v))
            support_count+=1
s=2*N+2
bal=2*G[N]
for i in range(1,N+1):
    v=2*avail(i,s)
    require(v>=2*G[i-1] and v+bal>=2*max(G[s-2]-V,G[s-3]-W),('tail join',i))
    if i>=3:require(v+bal>=2*(G[i-1]+G[s-i-1]),('tail join interior',i))
require(G[N]>=2*b[N+1]+scale*C/(2*N) and g[N]>=h[2*N+1], 'tail transition')
for i in range(N+1,2*N+1):
    for j in range(3,N+1):
        support_count+=1
        require((2*j-i-1)*g[i]+G[i-1]-G[j-1]>=b[i],('balanced',i,j))
rho, delta, tau = F(414,1000), F(23,100), F(7,100)
require(2*N*(N-1)>=((1+rho)*N-F(1,2)-delta)**2 and rho*N>2*delta, 'tail')
require((1+rho)**2<2<(1+rho)*(1+2*delta), 'quadratic')
require((1+rho)*C>=2+tau and (1-delta)*C*N>=2+tau*(N+2) and (1-delta)*C>tau, 'guard growth')
# For x>=0, exp(-x) is at most the even Taylor polynomial at -x/64
# raised to the 64th power. Fixed-point division is rounded outwards.
prec = 10**36
@lru_cache(None)
def upper(t):
    require(0<=t<=64*scale,'range')
    x = (prec*t)//(64*scale)
    lo=hi=prec
    for i in range(24,0,-1):
        lo,hi=prec-((x+1)*hi+i*prec-1)//(i*prec),prec-(x*lo)//(i*prec)
    require(hi>0,'series sign')
    for _ in range(6):hi=(hi*hi+prec-1)//prec
    return hi
def L(x):
    result=prec-upper(x)
    require(result>0,"positive log argument")
    return result
require(L(2*h[1])*2>=prec and 10*h[3]<=scale, 'initial log')
for d in range(2,N+2):
    require(L(2*h[d])>upper(H[d]+h[2]), ('degree',d))
require(L(2*h[1]+h[2])>upper(3*h[1]-h[2]),'child stops')
guard=scale*1759//10000
ln2=scale*693148//1000000
require(upper(ln2)*2<prec,'log 2')
# guard < (7/200)log(386/7) + log(200/193)
# Lower bound on exp(-guard) using 21 terms including the linear term.
term=F(1)
for i in range(21,0,-1):term=1-F(1759,10000*i)*term
require(term>0 and (term*F(200,193))**200*F(386,7)**7>1,'tail guard')
require(L(2*h[N+1])**2>prec*upper(2*H[N+1]+h[1]+h[2]+guard-ln2),'guard')
log_count=0
for a in range(3,M+1):
    t=h[a-1]+7*h[a]//4 if a<M else 0
    for c in range(2,min(a-1,N)+1):
        log_count+=1
        credit=r[c-1]*max(0,a-1-k[c-1])+r[c]*max(0,a-k[c])
        require(L(2*h[a])*L(t+h[c])>prec*upper(H[a]+H[c]+h[1]+h[2]+credit), ('paired',a,c))
# The gap is paid by the unused part of each eligible singleton budget.
gap=V-W
require(h[1]-h[2]>=gap,'ordinary multi-label group')
def singleton(d,extra,transfer):
    allowance=H[d]+2*h[1]+(h[2] if d>=2 else 0)+transfer-gap
    return L(h[d]+extra)>upper(allowance)
for d in (1,2):
    require(singleton(d,0,0), ('small singleton',d))
require(L(2*h[N+1])>upper(H[N+1]+h[2]-gap),'tail singleton')
singleton_count=0
for d in range(3,N+1):
    for a in range(d+1,M+1):
        singleton_count+=1
        extra=(h[a]+h[a-1]) if a<M else 0
        transfer=r[d]*max(0,a-1-k[d])
        require(singleton(d,extra,transfer),('singleton',a,d))
def reciprocal_lower(z):
    # Odd Taylor polynomial at -z strictly underestimates exp(-z) for z>0.
    value=F(1)
    for i in range(23,0,-1):value=1-z*value/i
    require(z>=0 and value>0,'reciprocal sign')
    return value
S=F(sum(h[:N+1]),scale)+C/N
require(target>1 and reciprocal_lower(S)*target>1,'target')
print('Independent two-fee verification passed.')
print('N =',N,'M =',M,'C =',C,'S =',S,'exp(S) <',target)
print('Support comparisons:',support_count)
print('Paired comparisons:',log_count)
print('Singleton comparisons:',singleton_count)
for n in orders:
    if n==1:
        limit=1
    else:
        z=F(sum(h[1:min(n,N+1)]),scale)
        if n>N+1:
            z+=C/N-C/(n-1)
        # Upward-round one factor of exp(z) before exponentiation,
        # retaining 40 decimal places to keep bigger orders inexpensive.
        v=reciprocal_lower(z)
        digits=10**40
        hi=(digits*v.denominator+v.numerator-1)//v.numerator
        limit=(hi**n-1)//(digits**n)
    print('M(%d) <=' % n, limit)
