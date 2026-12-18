import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
from itertools import combinations_with_replacement as multisets

if not __debug__:raise RuntimeError("Use assertions.")
def lo(x):
    assert isinstance(x,(int,Q))
    x=Q(x)
    return sum(x**i/factorial(i) for i in range(22))
def hi(x):
    assert lo(-x)>0
    return 1/lo(-x)
def floor(x):return Q((x*10**6)//1,10**6)
@lru_cache(None)
def up(x):return -floor(-hi(x))
@lru_cache(None)
def down(x):return floor(lo(x))

u=list(map(Q,['.13994','.08918','.0585','.042','.032']))
v=list(map(Q,['.139904','.08912','.052','.040','0']))
fees=list(map(Q,['.15746','.140','.163','.173','.180']))
extra=list(map(Q,['0','.0075','.0075','.0075','.0025']))
h=Q('.34657')
pairs=list(multisets(range(5),2))[1:]
def H(i):return sum(u[a] for a in i)/2
def demand(i):return sum(fees[a] for a in i)
@lru_cache(None)
def J(a,b):
    x,y=v[a],u[b]
    if a==b:return 0
    assert x>y
    t=(1-hi(-x-y))**2/((1-lo(-2*x))*(1-lo(-2*y)))
    assert t>1
    return floor(2*(t-1)/(t+1))
def opposite(i):return (0,1) if 0 in i else (1,1)

def singles(i,m,n):
    j=opposite(i)
    p=H(i)+H(j)+(m+n)*Q('.34658')+(2-m-n)*u[0]
    r,c,l=down(-p),up(H(i)-h),up(H(j)-h)
    inc=sum(extra[a] for a in i)+Q('.0075')*(2-i.count(0))
    w=demand(i)+(inc if m or not n else 0)-Q('.22')*m-Q('.10')*n-(1-m)*J(*i)
    def rec(x,y,k):
        if 11*x>=4*w:return
        X,Y=up(y),up((4*w-11*x)/5)
        if max(c*Y,l*X)<1 and r*(1-c*Y)*(1-l*X)>=(X-1)*(Y-1):return
        assert k<20,(i,m,n,x,y)
        z=(x+y)/2
        rec(x,z,k+1);rec(z,y,k+1)
    rec(Q(0),Q('0.6'),0)

def star(i,j,term):
    a,b,c,d=sorted(i+j)
    w=demand(i+j)-J(a,d)-J(b,c)-Q('.10')*term
    p=H(opposite((a,b)))
    r=down(-H(i)-H(j))
    s=down(-p-(Q('.34658') if term else u[0]))
    D,E,F=up(H(i)-h),up(H(j)-h),up(p-h)
    def excluded(X,Y,Z):
        g,t=max(0,1-D*Y),max(0,1-E*Z)
        b=c=s
        for _ in range(4):
            f1,f2=min(F,up(-h)/b),min(F,up(-h)/c)
            k,m=1-f1*X,1-f2*X
            L=2*s*(1-f1*f2*X)/(1+s)
            a,e=r*g*b/(Y-1),r*t*c/(Z-1)
            P,Q0=max(0,(k+e*L)/(1+e)),max(0,(m+a*L)/(1+a))
            if a*e>1:
                U,V=(-k-e*m)/(a*e-1),(-m-a*k)/(a*e-1)
                if U<P or V<Q0 or U+V<L:return True
                b=max(b,floor(1/(1+(1-r)*U/(Y-1))))
                c=max(c,floor(1/(1+(1-r)*V/(Z-1))))
            if a*e<1:
                P=max(P,(k+e*m)/(1-a*e))
                Q0=max(Q0,(m+a*k)/(1-a*e))
            if max(a*P+b*e*Q0,e*Q0+c*a*P)>=X-1:return True
            if g:b=max(b,floor(1-(1-r)*(X-1-b*e*Q0)/(r*g)))
            if t:c=max(c,floor(1-(1-r)*(X-1-c*a*P)/(r*t)))
        return False
    def rec(x,y,u,k):
        z=(4*w-6*x)/5-y
        if z<=0 or excluded(up(x+u),up(y+u),up(z)):return
        assert k<16,(i,j,term,x,y,z)
        for a in (x,x+u/2):
            for b in (y,y+u/2):rec(a,b,u/2,k+1)
    rec(Q(0),Q(0),Q('.6'),0)

def check():
    assert J(0,1)>=Q('.047')
    both=h+v[0]
    assert hi(-both)+hi(-2*both)<1
    assert hi(Q('.58'))<2*Q('.48')*Q('.656')/Q('.344')
    assert Q('.7463')**2*(1+Q('.7463'))/2>Q('.48')
    for i in pairs:
        for m in (0,1):
            for n in (0,1):singles(i,m,n)
    for i,j in multisets(pairs,2):
        for term in (0,1):star(i,j,term)
    print('Single links passed for 56 one-neighbor and 210 two-neighbor cases.')

def check_double(h,unit):
    # Ordinary two-swap comparison on a nonsaturated set of four labels.
    z=Q('.15746')
    lam=list(map(Q,['.20244','.248','.264','.273']))
    w=list(map(Q,['.1475','.1705','.1805','.1825']))
    assert 1+lo(-2*u[0])>Q('1.5')*hi(z)
    for i in range(1,5):
        assert fees[i]+extra[i]==w[i-1] and 0<=extra[i]<=Q('.01')
        assert 1+lo(-2*u[i])>Q('1.5')*hi(w[i-1]+Q('.054'))
        assert 1+lo(-2*u[i])>Q('1.5')*hi(lam[i-1]-(Q('.0175') if i>=2 else 0))
    assert 2*Q('.054')>6*Q('.0175')
    a,b=v[0],u[2]
    assert (1-hi(-2*(a+b)))**2>hi(Q('.108'))*(1-lo(-4*a))*(1-lo(-4*b))
    # Include both complete layers when every third support has size four.
    for d in range(3,21):
        a,b=Q(h[d],unit),Q(h[d-1],unit)
        assert 1-hi(-4*(a+b))>3*hi(lam[min(d,6)-3])*(1-lo(-2*a)),('two layers',d)
    assert (1+lo(-2*a))*(1+lo(-4*a))>3*hi(lam[-1])
    print('Double-edge payments checked, including two complete layers.')

if __name__=='__main__':check()
