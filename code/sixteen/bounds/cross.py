"""Cross-window inequalities for triple counts. Exact rational arithmetic only."""
from functools import cache
from math import comb
from fractions import Fraction as F
from pathlib import Path
import json
from counts import C, reserve, joint
import active

class Form(dict):
    def __mul__(self, factor):
        return Form({k: factor*x for k,x in self.items()})
    __rmul__ = __mul__
    def __add__(self, other):
        out = Form(self)
        for k,x in other.items():
            out[k] = out.get(k,0) + x
        return out
    def __sub__(self, other):
        return self + (-1)*other

def W(*p):
    # The index specifies an ordered tuple of lengths minus one.
    if sum(p)+2*len(p)>16:
        return Form()
    return Form({tuple(sorted(p)):1})

def histogram(*p):
    n = 16 - 2*len(p) - sum(p)
    tails = [n*W(*p)] + [W(*p,d)-W(*p,d+1) for d in range(n)]
    return [a-b for a,b in zip(tails,tails[1:])]

def row(n,d,r):
    q,odd = divmod(max(0,d-r),2)
    s = n-2-r
    single = C(s)
    if odd and q>=2 and r>=3 and 5<=s<=8:
        single = min(single,(15*C(s)+10*C(s-2)+50)//25)
    return q*joint(s) + odd*single

def dot(h,f):
    return sum((x*f(d) for d,x in enumerate(h)),Form())

def allowance(p,r):
    n = 16-2*len(p)-sum(p)
    return dot(histogram(*p),lambda d:row(n,d,r))-F(1,2)*W(*p,r,0)

@cache
def correction(n,t,r,tau):
    # k denotes sum (r-d)_+ in this local history, z its event count.
    R = [reserve(n,t,r,j) for j in range(n+1)]
    rho = max(R)
    ratio = None
    for k in range(1,n*r+1):
        lo = max(0,(n*r-k+1)//2)
        # Beyond z=22 the positive part vanishes and the envelope increases.
        for z in range(lo,max(lo,22)+1):
            floor = max([0]+[2*v+(z+r+1-2*j)*k for j,v in enumerate(R)])
            value = F(floor+tau*max(0,22-z)-2*rho,k)
            ratio = value if ratio is None else min(ratio,value)
    return rho,ratio

@cache
def fee(b,u):
    # Cover b-windows using the groups of six-event windows on the same line.
    assert 0<=b<=4
    assert 7<=u<=15
    factor = F(u-b,(u-4)//2)
    for d in range(6,16):
        count = d-b
        groups = (d-4)//2
        for i in range(count*groups):
            position = i//groups
            g = i//count
            length = min(7,d-2*g)
            assert 2*g<=position and position+b<2*g+length
    def remainder(d):
        return 22*max(0,max(0,d-b)-factor*max(0,(d-4)//2))
    return factor*allowance((),5)+dot(histogram(),remainder)

def inequality(w,lower,key):
    # Each named linear form is nonnegative. Names use space-separated fields.
    kind,*data = key.split()
    args = tuple(map(int,data))
    assert 6<=w<=8 and 0<=lower<=120
    if kind=='tail':
        assert lower==120
        if args==(5,):
            return F(1,2)*W(5,0)-F(1,2)*W(1,0)+28*W(0)-2*active.best(16,w,5)[0]*W()
        assert args==(3,3)
        val,coeff=active.local()
        return (F(1,2)*W(3,3,0)-F(1,2)*W(3,1,0)+9*W(3,0)-val*W(3)
                -sum((c*h for c,h in zip(coeff,histogram(3))),Form()))
    if kind=='line':
        d,*p=args
        assert len(p)<=2 and min([d]+p)>=0
        assert d<16-sum(p)-2*len(p)
        return histogram(*p)[d]
    if kind=='row':
        r,*p=args
        assert len(p)<=1 and min([r]+p)>=0 and 1<=r<=14-sum(p)-2*len(p)
        return allowance(p,r)
    if kind=='main':
        r,j=args
        assert 1<=r<=14 and 0<=j<=16
        Z=F(1,2)*W(r,0)-F(1,2)*W(0,0)+(7*r)*W(0)
        K=dot(histogram(),lambda d:max(0,r-d))
        return Z-2*reserve(16,w,r,j)*W()-(lower+r+1-2*j)*K
    assert kind=='local'
    b,r,tau,u=args
    n=14-b
    assert 0<=b<=10 and 1<=r<=n-2 and tau>=0
    t=min(w-1,n//2)
    Z=F(1,2)*W(b,r,0)-F(1,2)*W(b,0,0)+F(r*(n-2),2)*W(b,0)
    K=dot(histogram(b),lambda d:max(0,r-d))
    rho,gamma=correction(n,t,r,tau)
    extra=tau*fee(b,u) if tau else Form()
    return Z+extra-2*rho*W(b)-gamma*K

def verify(w,lower,multipliers):
    # Suppose the sum of named forms is nonnegative. Add it to V.
    total=F(1,48)*W(0,0,0)
    for name,amt in multipliers.items():
        assert isinstance(amt,int) and amt>0
        total=total+F(amt,10**16)*inequality(w,lower,name)
    intercept=total.pop((),0)
    slope=2*total.pop((0,),0)
    error=sum(max(0,v)*240**len(p) for p,v in total.items())
    assert error<F(1,100)
    return lower,intercept+error,slope

@cache
def lines(w):
    data=json.loads(Path(__file__).with_name("cross.json").read_text())
    return [verify(w,threshold,weights) for threshold,weights in data[str(w)]]

def bound(w,m):
    assert 6<=w<=8 and 0<=m<=120
    cap=min([comb(m,3)]+[(c+a*m)//1 for low,c,a in lines(w) if m>=low])
    assert cap>=0
    return cap

if __name__=='__main__':
    for w in (6,7,8):
        caps=[bound(w,m) for m in range(121)]
        print('width',w,'witnesses',len(lines(w)),'triple cap',max(caps))
        print('m=50 through 120 by tens',caps[50::10])
