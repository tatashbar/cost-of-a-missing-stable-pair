"""Independent bound on the best possible coefficient with the fixed table layout.
Uses only a subset of the conditions. All affine expressions must be >= 0.
"""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # lets python -I find the modules next to this file
from limit import loglo
from linkcheck import lo

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

folder = Path(__file__).resolve().parent
table = [list(map(int,l.split())) for l in (folder/'weights.txt').read_text().splitlines()[3:]]
N = len(table)
assert N == 282
C = Q('1.4639322')
k = [0]+[l[-1] for l in table]
center = {('h',i):Q(row[1],10**15) for i,row in enumerate(table,1)}

class Row(dict):
    # Constant entry is keyed by None.
    def __add__(self,other):
        a = Row(self)
        for j,v in (other if isinstance(other,dict) else {None:other}).items():
            a[j] = a.get(j,0)+v
        return a
    __radd__ = __add__
    def __mul__(self,s):
        return Row({j:v*s for j,v in self.items()})
    __rmul__ = __mul__
    def __neg__(self): return self*(-1)
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return (-self)+b
    def __truediv__(self,b): return self*Q(1,b)

def var(name,i=0): return Row({(name,i):Q(1)})
zero = Row()
V, lam = var('V'),var('lambda')
h,g,b,r = ([zero]+[var(tag,i) for i in range(1,N+1)] for tag in 'hgbr')
g[1]=g[2]=b[1]=b[2]=b[3]=zero
for i in range(N+1,2*N+2):
    h.append(Row({None:C/(i*(i-1))}))
    g.append(h[i]/2)
    b.append(h[i]*(Q('.414')*i-Q('.23')))
G,H = [zero],[zero]
for i in range(1,len(h)):
    G.append(G[-1]+g[i])
    H.append(H[-1]+h[i]*(i+1)+b[i])

def tangent(x):
    z = sum(a*(1 if j is None else center[j]) for j,a in x.items())
    y = Q(10**12//(lo(z)-1),10**12)
    assert y>0
    return loglo(1+y)+y*loglo(1+1/y)-x*y

def sigma(i): return H[i]-tangent(2*h[i])
def R(i,s): return r[i]*max(0,s-k[i])
def P(t,y):
    return (R(t,y)+R(t-1,y-1)+g[t]*max(0,y-t-1)+g[t-1]*max(0,y-t-2)
            +V*((y>=5)+(y>=6))*(t==2)-Q('.013')*(t==3 and y>=5))

def row(tag,args,case):
    if tag=='h1': return h[1]-loglo(Q(2))/2
    if tag=='split': return g[4]-V if case else V-g[4]
    if tag=='tail': return sigma(N+1)+h[2]-lam-V
    i = args[0]
    if tag=='bal':
        j = args[1]
        assert N<i<=2*N and 3<=j<=N
        return (2*j-i-1)*h[i]/2+G[i-1]-G[j-1]-b[i]
    assert 1<=i<=N
    if tag=='g':
        assert i>=3
        return g[i]-g[i+1]
    if tag=='slope':
        return h[i]-g[i]-r[i]-(V if i==1 else 0)-g[N+1]/2
    if tag=='sg':
        assert i>=2
        return sigma(i)+h[2]+(Q('.0984') if i==2 else lam)
    s = args[1]
    if tag=='sn3':
        assert i>=2 and s==4*N
        return H[i]+2*h[1]+h[2]+P(i,s-1)-lam-V-tangent(h[i])
    if tag=='par':
        assert 2<=i<s<=N
        return sigma(s)+H[i]+h[1]+h[2]+P(i,s)-tangent(h[i]+h[s-1]+Q('1.825')*h[s])
    assert 5<=s<=2*N+2 and i<s
    U = (s-max(4,i+1))*(h[i]-g[i])+G[i-1]-b[i]-R(i,s)
    B,T,D = G[s//2-1]+G[(s+1)//2-1],G[s-3],G[s-2]-V
    if tag=='init':
        assert i in (2,3)
        return U-(Q('.133') if i==2 else lam-Q('.133'))
    if tag=='initT':
        assert (i,s)==(3,6)
        # At s=6, B=0 and D-T=g4-V.
        return U-lam+Q('.133')-T+(D if case else T)/2
    fee = ((s-3)*V+lam if i==1 else 2*V if i==2 else 0)
    return U-fee-{'big0':B,'big1':D,'big2':T}[tag]/2

def lower(total):
    # After combining, all variables are nonnegative. Bound g_i,r_i by
    # h_i and b_i by sum_{j<=N} h_j. Take the maximum prefix average
    # for the remaining coefficients of decreasing h.
    def c(tag,i=0): return total.get((tag,i),0)
    cost = total.get(None,0)+Q('.065')*max(0,c('V'))+Q('.165')*max(0,c('lambda'))
    prefix = Q(0)
    factor = Q(0)
    for i in range(1,N+1):
        prefix += c('h',i)+max(0,c('g',i))+max(0,c('r',i))
        factor = max(factor,prefix/i)
    factor += sum(max(0,c('b',i)) for i in range(4,N+1))
    assert factor>0 and cost<0
    return -cost/factor+C/N

if __name__=='__main__':
    totals = [zero,zero]
    for line in (folder/'fixed-rows.txt').read_text().splitlines():
        tag,*data = line.split()
        *args,w0,w1 = map(int,data)
        for case,w in enumerate((w0,w1)):
            assert w>=0
            if w:
                totals[case] += row(tag,args,case)*Q(w,10**16)
    for case,expr in enumerate(totals):
        x = lower(expr)
        q = sum(x**j/factorial(j) for j in range(24))
        print('Case',case,'base lower bound rounded down in units of 10^-8:',int(q*10**8))
        assert q>Q('2.5268650')
