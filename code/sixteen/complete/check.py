"""Pair and triple caps for complete histories at sixteen couples with 117 to 120 events.
Rank-flow certificates for the end reserves (prices.json) and the rational triple verification (dual.json).
Python standard library only; run with assertions enabled."""
import sys, itertools, json
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'bounds'))  # the modules cross.py, counts.py, reserve.py of sixteen/bounds
from cross import F,W,row,inequality
from counts import upper
from reserve import transitions,cumulative
assert __debug__


def flows(w,m,r,T,tail):
    d=15-2*(120-m)
    for t in range(1,T):
        a=[(i,k) for i in range(t)for k in range(1,min(15,i+1)+1)if (i==0)==(k==1)]
        for (i,k),(j,l) in itertools.combinations_with_replacement(a,2):
            long=(i+j+1<t or i==j>0 and t==i+1 or i+1==j and t==j+1 and i>0)
            if long and m==120:continue

            row={}
            def add(name,x):row[name]=row.get(name,0)+x
            def h(i,k,j,l):
                if not i or long or t==j+1:return 0
                jump=t-i
                return (1+(jump==1 and j>0))*max(0,min(d-l+1,r-jump+1,l-jump)-(jump==1 and tail))
            for u,a in [(i,k),(j,l)]:
                add((u,a-1),1);add((t,a),-1)
            if long:add('long',1)
            for a in range(t,T):
                add(('cap',a),1)
                add(('cum',a),a-t+1)
            if m<120:
                def skipped(a,b,c,e):
                    # a is rank before the skipped event, b the current position on its line.
                    temp=max(0,min(d-b+1,r,b-1)-tail)
                    charge=temp*(1+(t==c+1))
                    if t>c+1:charge+=min(gap(e),max(0,min(d-e+1,r-t+a+2,e-t+a+1)))
                    return charge
                def gap(a):
                    return max(0,min(d-a+1,r,a-1)-tail)
                charge=[]
                if t>i+1: charge.append(skipped(i,k,j,l))
                if t>j+1: charge.append(skipped(j,l,i,k))
                if t>i+1 and t>j+1: charge.append(gap(k)+gap(l))
                if charge:
                    fresh=dict(row)
                    fresh.pop('long',None)
                    yield dict(fresh,skip=1), ((k<=r and k>tail)+(l<=r and l>tail))*(T-t)*2-2*min(charge)
            if m<120 and not long:yield dict(row,long=1),((k<=r and k>tail)+(l<=r and l>tail))*(T-t)*2
            yield row,((k<=r and k>tail)+(l<=r and l>tail))*(T-t)*2-2*h(i,k,j,l)-2*h(j,l,i,k)
def parse(path):
    data=json.loads(Path(path).read_text())
    return {tuple(map(int,key.split())):(T,{(tuple(k) if isinstance(k,list) else k):v for k,v in rows})for key,(T,rows) in data.items()}
def certify(w,m,r,tail,T,D):
    assert r in (5,6) and 117<=m<=120 and T<=17 and w==8 and tail in (0,1)
    assert T>=2 and all(type(a)==int and a>0 for a in D.values())
    cost=D.get((0,0),0)*16 + D.get('long',0)*3*(120-m)
    for t in range(1,T):
        cost+=D.get(('cap',t),0)*(len(transitions(16,w,t))-1)
        cost+=D.get(('cum',t),0)*cumulative(16,w,t)[-1]
    residual=over=0
    for row,c in flows(w,m,r,T,tail):
        if "skip" in row:over=max(over,c*10**9-sum(D.get(k,0)*v for k,v in row.items()))
        else:residual=max(residual,c*10**9-sum(D.get(k,0)*v for k,v in row.items()))
    assert "skip" not in D
    assert residual<100
    cost+=residual*m+over*(120-m)
    return 32*((r-tail)*T-r*(r+1)//2+tail)-cost//10**9

def final(m,r,tail,z):
    return F(1,2)*(W(r,0)-W(tail,0))+7*(r-tail)*W(0)-z*W()
def ub(m,vals):
    ans=[]
    for r in [5,6]:
        a=upper([row(16,d,r)for d in range(16)],16,2*m)
        ans.append((a+14*r*m-vals[m,r,0])//4)
    return min(ans)
def verify(m,vals,D):
    total=F(1,48)*W(0,0,0)
    for name,c in D.items():
        assert type(c)==int and c>0
        if name.startswith('new '):
            r,l=map(int,name.split()[1:])
            f=final(m,r,l,vals[m,r,l])
        else:f=inequality(8,m,name)
        total=total+F(c,10**16)*f
    hi=total.pop((),0)+2*m*total.pop((0,),0)
    error=sum(max(0,v)*240**len(p)for p,v in total.items())
    assert error<F(1,100)
    return (hi+error)//1

def check():
    vals={k:certify(8,*k,T,D) for k,(T,D) in parse(here/'prices.json').items()}
    assert set(vals)==set(itertools.product(range(117,121),(5,6),(0,1)))
    data=json.loads((here/'dual.json').read_text())
    assert set(data)==set(map(str,range(117,121)))
    out={}
    for m in range(117,121):
        reserve=[vals[m,r,t]for r in (5,6) for t in (0,1)]
        out[m]=ub(m,vals),verify(m,vals,data[str(m)])
        print(m,*reserve,*out[m])
    return out

if __name__=='__main__':
    assert check()=={117:(3038,29300),118:(3057,29554),119:(3078,29751),120:(3097,29876)}
