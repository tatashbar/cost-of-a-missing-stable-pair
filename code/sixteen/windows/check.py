"""Check the four certificate combinations without an LP solver. Run without -O."""
import json, sys
from pathlib import Path
from collections import defaultdict
from functools import cache
from math import comb
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'bounds'))  # cross.py of sixteen/bounds
from cross import W,Form,F,histogram,dot,row,reserve,joint
assert __debug__
SCALE=10**15
def objective():return F(1,48)*W(0,0,0)
def constr(m):
    for p in [()]+[(i,)for i in range(15)]+[(i,j)for i in range(13)for j in range(i,13-i)]:
        for d,h in enumerate(histogram(*p)):
            yield ('h',d,*p),h
    # Entries (5,0), (5,1), (6,0), (6,1) respectively. See v14/triples and v16/rank.
    reserves={117:(448,411,748,709),118:(467,434,795,738),
              119:(518,506,845,817),120:(608,583,944,908)}
    for r,l,z in zip([5,5,6,6],[0,1,0,1],reserves[m]):
        yield ('t',r,l),F(1,2)*(W(r,0)-W(l,0))+7*(r-l)*W(0)-z*W()

@cache
def reserve2(n,r,z):
 return max((max(reserve(n,n//2,r,j),n*r*j-n*r*(r+1)//2-2*z*(j-1)),j)for j in range(1,n+1))
def term(*p):return Form({p:1})
def local(b,z):
 n=14-b
 e=term('u',b,z)
 h=[term('h',b,z,i)if i<=z else Form()for i in range(n)]
 B=[term('w',b,z,j) if j<n-3 and j<z else Form()for j in range(n-1)]
 yield ('eq','pop',b,z),sum(h,Form())-n*e
 yield ('eq','lines',b,z),sum((i*v for i,v in enumerate(h)),Form())-2*z*e
 yield ('p',b,z),4*comb(z,2)*e-B[0]
 for r in range(1,n-3):
    def cap(d):
        l=max(0,d-r)
        return min(row(n,d,r),l*(z-d))
    yield ('row2',b,z,r),sum((cap(i)*v for i,v in enumerate(h)),Form())-B[r]
    Z=B[r]-B[0]+r*(n-2)*z*e
    v,T=reserve2(n,r,z)
    K=sum((max(0,r-i)*a for i,a in enumerate(h)),Form())
    yield ('lower',b,z,r),Z-2*v*e-(z+r+1-2*T)*K
    yield ('lower0',b,z,r),Z-sum((max(0,r-i)*(z-i)*a for i,a in enumerate(h)),Form())
 for i in range(n-3):yield ('cv',b,z,i),B[i]-2*B[i+1]+B[i+2]
def main(m,rows,L=6):
 for b in range(L):
    n=14-b
    Z=range(comb(n,2)+1)
    rows['eq','u',b]=W(b)-sum((term('u',b,z)for z in Z),Form())
    for i in range(n):
        rows['eq','h',b,i]=histogram(b)[i]-sum((term('h',b,z,i)for z in Z if i<=z),Form())
    for i in range(n-3):
        rows['eq','w',b,i]=F(1,2)*W(b,i,0)-sum((term('w',b,z,i)for z in Z if i<z),Form())
    for z in Z:rows.update(local(b,z))
 return rows
def extras(rows,L):
 for b in range(L):
    n=14-b
    for d in range(b+1,13):
        M=14-d
        for cut in list(range(4,comb(M,2)+1,4))+[comb(M,2)]:
            c=F(15-b,15-d)
            loss=sum((max(0,cut-z)*term('u',b,z)for z in range(comb(n,2)+1)),Form())
            rem=dot(histogram(),lambda k:cut*max(0,k-b-c*max(0,k-d)))
            if d<L:extra=sum((max(0,cut-z)*term('u',d,z)for z in range(comb(M,2)+1)),Form())
            else:
                if cut!=comb(M,2):continue
                extra=cut*W(d)-F(1,2)*W(d,0)
            rows['low',b,d,cut]=c*extra+rem-loss
 return rows
def new(rows,L):
 for d in range(1,11):
    s=14-d
    for kind in [1]:
        cut=joint(s)-comb(s,2)
        if cut<1:continue
        for b in range(min(L,d+1)):
            cnt=F(15-b,15-d)
            rem=dot(histogram(),lambda k:cut*max(0,k-b-cnt*max(0,k-d)))
            loss=sum((max(0,cut-z)*term('u',b,z)for z in range(comb(14-b,2)+1)),Form())
            M=dot(histogram(),lambda k:row(16,k,d))-F(1,2)*W(d,0)
            rows['clip',b,d,kind]=cnt*M+rem-loss
 return rows
def local_bounds(m,L):
 R=new(extras(main(m,dict(constr(m)),L),L),L)
 for b in range(L):
    n=14-b
    for z in range(comb(n,2)+1):
        e=term('u',b,z)
        h=[term('h',b,z,i)if i<=z else Form()for i in range(n)]
        B=[term('w',b,z,j) if j<n-3 and j<z else Form()for j in range(n-1)]
        R['comp',b,z]=4*comb(z,2)*e-B[0]-2*sum((comb(i,2)*v for i,v in enumerate(h)),Form())
        for r in range(1,n-3):
            Z=B[r]-B[0]+r*(n-2)*z*e
            K=sum((max(0,r-i)*a for i,a in enumerate(h)),Form())
            v,T=reserve2(n,r,z)
            for j in range(1,T):
                val=reserve(n,n//2,r,j)
                if val<v-z*(T-j):continue
                R['rs',b,z,r,j]=Z-2*val*e-(z+r+1-2*j)*K
            s=n-2-r
            if s==3:R['three',b,z,r]=sum((2*max(i-r,0)*v for i,v in enumerate(h)),Form())-B[r]
 return R

def tighten(m,L):
 R=local_bounds(m,L)
 for b in range(L):
    s=14-b
    C=comb(s,2)
    def H(x,t):return sum((term('u',x,z) for z in range(max(0,t),comb(14-x,2)+1)),Form())
    if b:
        A=joint(s)
        for t in range(A//2+1,C+1):
            R['adj',b,t]=W(b)-H(b,A-t+1)-H(b,t)+dot(histogram(),lambda k:max(0,k-b)%2)
            if b+1<L:
                # count adjacent (b+1)-windows whose intersection size at least u. Both b-windows >= u, and if x>=t, then y<=A-t
                for u in [A-t+1]:
                    R['center',b,t]=H(b,u)-H(b,t)-H(b+1,u)
    for j in range(b+1,L):
        c=F(15-b,15-j)
        for t in range(1,comb(14-j,2)+1):
            R['dist',b,j,t]=H(b,t)-c*H(j,t)
 return R
def up(m,L=7):
 R=tighten(m,L)
 for b in range(L):
    n=14-b
    for z in range(comb(n,2)+1):
        e=term('u',b,z)
        h=[term('h',b,z,i)if i<=z else Form()for i in range(n)]
        B=[term('w',b,z,j) if j<n-3 and j<z else Form()for j in range(n-1)]
        def A(d,j):
            p=max(0,d-j)
            if j==n-3:return 0
            a=row(n,d,j)
            if j==n-5:a=min(a,2*p)
            return min(p*(z-d),a)
        for j in range(1,n-3):
            def cap2(d):
                p=max(d-j,0)
                hi=A(d,j)
                if p==0:return 0
                for a in range(j+1,n-2):
                    t=a-j
                    # across all length p entries each interval contributes <=t unless it contains t+1 consecutive entries
                    hi=min(hi,t*(z-d)+A(d,a))
                    for k in [2,3,4]:
                        if t>=k or p<k:continue
                        blocks,extra=divmod(p,k)
                        hi=min(hi,blocks*(t*(z-d)+(k-t)*comb(max(0,n-2-a),2))+extra*comb(n-2-j,2))
                return hi
            R['rplus',b,z,j]=dot(h,cap2)-B[j]

        for j in range(1,n-2):
            R['lplus',b,z,j]=dot(h,lambda d:min([min(j,d)*(z-d)]+[i*(z-d)+A(d,i) for i in range(1,j)]))+B[j]-B[0]
 return R

def upper_bound(k):
    if k[0]=='u': return 240
    if k[0]=='h': return 240*16
    if k[0]=='w': return 240*240*120
    assert all(isinstance(v,int) for v in k)
    return 240**len(k)

def verify(m):
    rows=up(m)
    totals=defaultdict(F)
    totals.update(objective()*SCALE)
    certificate=json.loads((here/f'p{m}_7.json').read_text())
    for name,price in certificate:
        k=tuple(name)
        assert type(price)==int and (k[0]=='eq' or price>=0)
        for var,c in rows.pop(k).items():
            totals[var]+=price*c
    fixed=totals.pop((),0)+2*m*totals.pop((0,),0)
    error=sum(c*upper_bound(k) for k,c in totals.items() if c>0)
    limit=(fixed+error)//SCALE
    print(m,'prices',len(certificate),'fixed',fixed,'residual',error,'triples',limit)
    return limit

if __name__=='__main__':
    print('Scale',SCALE)
    results=[verify(m) for m in range(117,121)]
    assert results==[29098,29251,29301,29267]
