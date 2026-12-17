"""Exact verification of the eight end reserves at 119 and 120 events and the pair caps U'_119, U'_120.
Usage (from any folder): python3 -I check.py DIR, where DIR holds the files cl7 and meta9 written by
"past 7 2 > DIR/cl7" and "past 9 0 > DIR/meta9". Uses ../complete/check.py and ../complete/dual.json."""
from pathlib import Path
from runpy import run_path
import sys,itertools,json
assert __debug__
base=Path(__file__).resolve().parent
prev=run_path(str(base.parent/'complete'/'check.py'))
data=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
transitions,cumulative,ub,verify=[prev[i] for i in ('transitions','cumulative','ub','verify')]

from collections import Counter
from functools import cache
@cache
def records(S,E):
    states=set()
    for line in open(data/(('cl' if E else 'meta')+str(S))):
        t,L,e,i,k,p,h,g,j,l,q,w,a,long=map(int,line.split())
        if e>E:continue
        def head(t,v):
           return v if (E==0 or t<=6) else (1000*(v//1000)+1)
        U=(i,k,head(i,p),head(t,h),g)
        V=(j,l,head(j,q),head(t,w),a)
        states.add((t,L,long,*sorted([U,V])))
    return sorted(states)
def flow(w,m,r,T,tail):
    d=15-2*(120-m)
    def addrank(row,t):
        for a in range(t,T):
            row['cap',a]=1
            row['cum',a]=a-t+1
    def score(k):return int(tail<k<=r)
    S=9 if m==120 else 7
    for key,c in prices(S,m,r,T,tail):
        t=key[0]
        row=Counter(dict(key[1:]))
        addrank(row,t)
        yield row,c
    for t in range(S+1,T):

        a=[(i,k)for i in range(t)for k in range(1,i+2)if (i==0)==(k==1) and k<=15]
        for (i,k),(j,l) in itertools.combinations_with_replacement(a,2):
            u=(i,k-1);v=(j,l-1)
            row=Counter([u,v]);row[t,k]-=1;row[t,l]-=1;addrank(row,t)
            
            c=2*(T-t)*(score(k)+score(l))
            if m<120:
                # source event is longer itself
                b=dict(row,long=1)
                for q in [k,l]:b[t,q,'L']=b.get((t,q,'L'),0)-1
                yield b,c
                def gap(a):return max(0,min(d-a+1,r,a-1)-tail)
                def skipped(a,b,c,e):
                    charge=gap(b)*(1+(t==c+1))
                    if t>c+1:charge+=min(gap(e),max(0,min(d-e+1,r-t+a+2,e-t+a+1)))
                    return charge
                charge=[]
                if t>i+1:charge.append(skipped(i,k,j,l))
                if t>j+1:charge.append(skipped(j,l,i,k))
                if t>i+1 and t>j+1:charge.append(gap(k)+gap(l))
                if charge:yield dict(row,skip=1),c-2*min(charge)
            # At least one incoming line has designated a longer prior event.
            if m<120:
                def half(i,k,j,l):
                    if not i or t==j+1:return 0
                    jump=t-i
                    return max(0,min(d-l+1,r-jump+1,l-jump)-(jump==1 and tail))
                for k0 in {u,v}:
                    if not k0[0]:continue
                    b=dict(row,post=1);b[k0+('L',)]=1
                    if i+j+1>=t:
                        yield b,c-2*half(i,k,j,l)-2*half(j,l,i,k)
                    if t>(u if k0==v else v)[0]+1:
                        yield dict(b,skip=1),c
            if i+j+1<t or i==j>0 and t==i+1 or i+1==j and t==j+1 and i>0:continue
            def h(i,k,j,l):
                if not i or t==j+1:return 0
                jump=t-i
                return (1+(jump==1 and j>0))*max(0,min(d-l+1,r-jump+1,l-jump)-(jump==1 and tail))
            yield row,c-2*h(i,k,j,l)-2*h(j,l,i,k)

def prices(S,m,r,T,tail):
    d=15-2*(120-m)
    kee={}
    for t,L,charge,u,v in records(S,2*(120-m)):
        z=(u,v)
        row=Counter()
        if L:row['long']=L
        if charge:row['post' if charge==2 else 'skip']=1
        c=0
        for i,k,fr,to,gaps in z:
            row[(i,k-1)]+=1
            row[t,k]-=1
            if fr:row[i,k-1,fr]+=1
            if fr>=2000:row[i,k-1,'L']+=1
            if to>=2000:row[t,k,'L']-=1
            row[t,k,to]-=1
            c+=2*(T-t)*int(tail<k<=r)-2*sum(max(0,min(d-k+1,r-a+1,k-a)-tail*(a==1))*((gaps>>(3*(a-1)))&7) for a in range(1,k))
        key=(t,*row.items())
        kee[key]=max(c,kee.get(key,-1000000))
    return kee.items()

def verify_flow(m,r,b,T):
    D={(k if type(k)==str else tuple(k)):v for k,v in json.loads((base/f'{m}_{r}_{b}.json').read_text())}
    assert all(type(v)==int and v>=0 for v in D.values())
    cost=16*D.get((0,0),0)+(120-m)*(D.get('long',0)+2*D.get('post',0)+D.get('skip',0))
    for t in range(1,T):
        cost+=D.get(('cap',t),0)*(len(transitions(16,8,t))-1)
        cost+=D.get(('cum',t),0)*cumulative(16,8,t)[-1]
    residual=0
    rows=0
    for row,target in flow(8,m,r,T,b):
        residual=max(residual,10**9*target-sum(D.get(k,0)*v for k,v in row.items()))
        rows+=1
    assert residual<100
    cost+=residual*m
    reserve=32*((r-b)*T-r*(r+1)//2+b)-cost//10**9
    print('rank model',m,r,b,'rows',rows,'residual',residual,'reserve',reserve,flush=True)
    return reserve
def main():
    for m in (119,120):
        vals={(m,r,b):verify_flow(m,r,b,17) for r in (5,6) for b in (0,1)}
        u=ub(m,vals)
        assert u=={119:3076,120:3084}[m]
        print('pair cap',m,u,flush=True)
if __name__=='__main__':main()
