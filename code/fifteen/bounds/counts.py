"""Integer and rational checks for the paired-window estimates.
The only import from this package is the short early-past recurrence.
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # lets python -I find the sibling modules
from fractions import Fraction as F
from functools import cache
from math import comb
from pathlib import Path
from math import lcm
from edge import early
from small import data


def C(n):
    return n*(n-1)//2


@cache
def reserve(n,w,r,t):
    return n*r*t-n*r*(r+1)//2-2*sum(early(n,w,j) for j in range(t))


@cache
def best(n,w,r,m):
    # When no positive reserve is available use a zero penalty too.
    return max([(0,-1)]+[(reserve(n,w,r,t),t)
                         for t in range(min(m//2,2*n)+1)
                         if reserve(n,w,r,t)>0])


def joint(s):
    return (s-1)*(s-2)+2


def row(n,d,r):
    s=n-r-2
    pairs,odd=divmod(max(d-r,0),2)
    base=pairs*joint(s)+odd*C(s)
    if n<=11 and s>=5 and r>=3 and pairs>=2 and odd:
        # Three windows at offsets -2, 0 and 2, all even-indexed.
        assert 5<=s<=6
        cap=15*C(s)+10*C(s-2)+50
        return min(base,pairs*joint(s)+cap//25)
    return base


def upper(values,lines,total):
    # Max-plus recurrence over exact designated line lengths.
    unreachable=None
    v=[0]+[unreachable]*total
    for i in range(lines):
        u=[unreachable]*(total+1)
        for j,y in enumerate(v):
            if y is None:continue
            for d,a in enumerate(values[:total-j+1]):
                b=y+a
                if u[j+d] is None or b>u[j+d]:u[j+d]=b
        v=u
    assert v[total] is not None
    return v[total]


def pairs(n,w,m):
    bound=C(m)
    for r in range(2,min(4,n-4)+1):
        R,t=best(n,w,r,m)
        pen=m+r+1-2*t if t>=0 else 0
        q=[row(n,d,r)-pen*max(0,r-d) for d in range(n)]
        bound=min(bound,(r*(n-2)*m+upper(q,n,2*m)-2*R)//4)
    assert bound>=0
    return bound


@cache
def slopes(n,w):
    s=n-5
    values=[pairs(s,min(w-1,s//2),i) for i in range(C(s)+1)]
    if n<=14:
        return max(F(values[i],i) for i in range(1,len(values))),0
    a=F(81,10) if n==15 else (F(193,20) if w==5 else F(97,10))
    b=max(x+y-a*(i+j) for i,x in enumerate(values)
          for j,y in enumerate(values) if i+j<=joint(s))
    return a,b


def fraction(n,m):
    dmin=2*m-(n-1)**2
    if dmin<6:return F(0)
    return min(F(4 if n==15 and d==14 else (d-4)//2,d) for d in range(dmin,n))


@cache
def correction(n,w,alpha):
    t=n-2
    a,_=slopes(n,w)
    K=F(3*(n-4),4)+a
    R=[reserve(t,w-1,3,j) for j in range(t+1)]
    rho=max(R)
    gamma=a
    for z in range(C(t)+1):
        f=max(0,joint(n-7)-C(n-7)-z)
        for k in range(max(0,3*t-2*z),3*t+1):
            H=max(0,max(2*y+(z+4-2*j)*k for j,y in enumerate(R)))
            credit=F(H,2)+2*alpha*K*f
            if k==0:assert credit>=rho
            else:gamma=min(gamma,(credit-rho)/k)
    return rho,gamma

def better(n,w,m):
    t=n-2
    a,b=slopes(n,w)
    K=F(3*(n-4),4)+a
    rho,gamma=correction(n,w,fraction(n,m))
    c=F(3,5)*(a-gamma)
    assert 0<=c<=K
    R,T=best(n,w,5,m)
    penalty=(m+6-2*T) if T>=0 else 0
    A=[];B=[]
    for d in range(n):
        h=200 if n==15 and d==14 else row(n,d,5)
        f=penalty*max(0,5-d)
        A.append(h-f)
        B.append(K*h-(K-c)*f+b*max(0,(d-2)//2))
    u=lcm(*(x.denominator for x in B))
    Q=F(upper([int(x*u) for x in B],n,2*m),u)
    U=min(C(m),(5*t*m+upper(A,n,2*m)-2*R)//4)
    W=5*t*K*m+Q-(K-c)*2*R-(3*t*a+rho)*m
    V=min(comb(m,3),int(W//6))
    assert V>=0 and U>=0
    return U,V
def rate(n,w):
    p=Path(__file__).resolve().parent.parent/"prices"/f"n{n}w{w}.txt"
    a,b,dim,A,B=map(int,p.read_text().splitlines()[0].split())
    assert (a,b,dim)==(n,w,3) and A>0 and B>0
    return F(A,B)

def check_small():
    _,p,visits,_=data()
    assert max(m for s,m in p if s<=3)==2
    assert max(q for (s,m),q in p.items() if s<=4)==3
    assert max(p.values())==7
    print('Histories on up to five labels',visits)

@cache
def smallpair(n):
    return max(pairs(n,n//2,z) for z in range(C(n)+1))

def tiny(n):
    if n<6:return (0,1,2,3,10,18)[n]
    if n<=7:
        U=(2*(n-2)*C(n)+n*row(n,n-1,2))//4
        V=U//(9-n)
        tail=0
    else:
        U=smallpair(n)
        p={4:3,5:7,6:smallpair(6),7:smallpair(7)}[n-4]
        V=(2*(n-4)*U+n*(n-3)*p)//6
        tail=int(rate(n,n//2)*V)
    print(n,'pair and triple caps',U,V,'tail',tail)
    return 1+C(n)+U+V+tail

def table(n,w):
    r=rate(n,w)
    records=[]
    for m in range(C(n)+1):
        U,V=better(n,w,m)
        records.append((1+m+U+V+int(r*V),m,U,V))
    first=next((m for J,m,U,V in records if J>=195472),None)
    print('n w slope',n,w,*slopes(n,w),'parameters',best(n,w,5,C(n)),correction(n,w,fraction(n,C(n))))
    print('maxima U,V',*(max(row[i] for row in records) for i in (2,3)))
    print('joint max',max(records),'first',first,'below',max(records[:first]) if first else '-')
    return max(records)[0]

if __name__=='__main__':
    check_small()
    c={j:tiny(j) for j in range(1,12)}
    for j in range(12,16):c[j]=table(j,j//2)
    caps=[table(16,w) for w in range(5,9)]
    print('population caps',list(c.values()))
    print('split products',[c[i]*c[16-i] for i in range(1,9)])
    print('sixteen widths 5 through 8',caps)
    assert max(c[i]*c[16-i] for i in range(1,9))<195472
