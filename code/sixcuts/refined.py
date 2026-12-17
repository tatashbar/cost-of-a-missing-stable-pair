"""Exact mixed gate certificate for width six, combined with the bound for deficient antichains
(41 delta_4 <= 458 delta_3, checked by deficits.py). Requires Python 3.10+ with assertions.
Prints B_* - Theta_+, Theta_empty and A_* + H, the three numbers of main/stats."""
from ast import literal_eval
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement as cw, permutations
from math import comb

SCALE=10**9
LOSS=500
assert __debug__
raw=open('credits.txt').readlines()
A3,alpha3,alpha4,alpha5=map(int,raw[0].split())
eta=int(open('eta.txt').read())
assert 0<=eta<=SCALE-LOSS
# Use the upper integer rounding of 11.18 eta here and in A3.
advance=(1118*eta+99)//100
A3+=advance
alpha3-=advance
alpha4+=eta
cut_cost={tuple(map(int,key)):int(value) for key,value in map(str.split,raw[1:])}
assert set(cut_cost)=={s for s in cw(range(2,7),6) if sum(s)<=16}
price=Counter()
for line in open('gates.txt'):
    value,key=line.split(' ',1)
    k=literal_eval(key)
    assert k not in price
    price[k]=int(value)
    assert k[0]=='p' or price[k]>=0
types=[t for n in range(6) for t in cw(range(1,7),n) if sum(t)<=6 and t.count(1)<=4]
def p(t):
    # Number of choices of current wires hitting every output group.
    a=[comb(6-sum(t),j) for j in range(7-sum(t))]
    for d in t:
        b=[0]*(len(a)+d)
        for i,u in enumerate(a):
            for j in range(1,d+1):b[i+j]+=u*comb(d,j)
        a=b
    return a
def size(a,b):return 2*a+b
def cap(a,b):
 if a==0:return 0
 s=size(a,b)
 return {(2,1):6,(1,1):1,(1,2):4,(3,0):12}.get((a,b),comb(s,2)-a)
@cache
def ts(d,a,b):
 return [(i,j) for i in range(d,a+1) for j in range(int(d==1),b+1)]
@cache
def cells(t,a,b):
 if t==():return [()]
 return [(x,)+r for x in ts(t[0],a,b) for r in cells(t[1:],a-x[0],b-x[1])]
def init(a,b):return [t for t in types if t and sum(t)<=a and t.count(1)<=b]
def less(x,y):return x[0]<=y[0] and x[1]<=y[1]
@cache
def bound(a,b,r,s):
 if r<1:return 0
 if (r,s)==(1,1):return min(a,b)
 v=0
 for t in init(a,b):
  for p in cells(t,a,b):
   if all(less(u,(r,s)) for u in p):
    costs=[cap(*u)for u in p];z=cap(r,s)
    h=[z-u for u in costs]
    v=max(v,sum(costs)+min(sum(h)//2,sum(h)-max(h)))
 return min(v,cap(a,b))

A=(1,1);B=(1,2);C=(1,3);D=(2,0);E=(2,1)
small=(A,B,C,D,E)
@cache
def profiles(a,b):
 M=(1<<a)-1
 color=lambda x:((x&M).bit_count(),(x&~M).bit_count())
 supports=[s for s in range(1,1<<(a+b)) if color(s) in small]
 supports.sort(key=lambda s:(size(*color(s)),s));slots={s:[i for i in range(a+b) if s>>i&1]for s in supports}
 opts={s:[t for t in supports if t&s==t]for s in supports}
 pro=set();z=[0]*(a+b);active=[];touch=[]
 def rec(j):
    pro.add(tuple(sorted((color(s),color(f),tuple(sorted(color(w)for w in active if w!=s and s&w==w)))for s,f in zip(active,touch))))
    for k in range(j,len(supports)):
      s=supports[k];L=[]
      for t in opts[s]:
        v=t
        for i in slots[t]:v|=z[i]
        if v!=s:continue
        L.append(t)
      if not L:continue
      active.append(s)
      for t in L:
        w=tuple(z[i]for i in slots[t]);
        for i in slots[t]:z[i]=s
        touch.append(t);rec(k+1);touch.pop()
        for i,v in zip(slots[t],w):z[i]=v
      active.pop()
 rec(0);return pro
def ws(t):
 m,n=6-sum(t),4-t.count(1)
 if not 2<=len(t)<=4:return [(0,0)]
 return [(i,j) for i in range(min(m,n)+1)for j in range((m-i)//2+1)]
def possible(t,r,d,u,w):
 if len(t)<2 or len(t)>=4:return True
 if u==A:return r==(w[0]+1,w[1])
 if u==D and d==2:return r[0]==w[0] and r[1] in (w[1],w[1]+1)
 # e has support u. Previous minima used limited to support. New minima must touch free slots there.
 m,n=6-sum(t),4-t.count(1)
 for i in range(min(r[0],w[0])+1):
    for j in range(min(r[1],w[1])+1):
       if i+2*j+u[0]>m or i+u[1]>n:continue
       if r[0]-i+2*(r[1]-j)>u[0]or r[0]-i>u[1]:continue
       if w[0]-i+w[1]-j > sum(u)-d-int(d==1) or w[1]-j>u[0]-d:continue
       return True
 return False

@cache
def discount(single):
    # Coordinate 0 of each pair counts M slots, coordinate 1 spare slots.
    valid=[]
    for support,c in cut_cost.items():
        for q in permutations(support,len(single)):
            if all(3<=s<=2+b and (a!=1 or s==2+b) for s,(a,b) in zip(q,single)):
                valid.append(c)
                break
    return max(valid)

def outgoing(t,r):
    m,n=6-sum(t),4-t.count(1)
    # Bound the charge of an extension with private support u.
    rectangles=ts(1,m,n)+[(x,0)for x in range(2,m+1)]
    f={z:price['f',t,r,z[0],z[1]]for z in rectangles}
    baseline=sum(f[z]*bound(m,n,*z) for z in rectangles)
    over=0
    residual={}
    for d in range(1,m+1):
        v=tuple(sorted(t+(d,)))
        for u in ts(d,m,n):
            if len(t)>=2 and ((u==A and not r[0])or (u==D and not r[1])):continue
            vals=[price['p',v,d,u,w]for w in ws(v)if possible(t,r,d,u,w)]
            if not vals:
                residual[d,u]=0
                continue
            extra=max(vals)-d*sum(f[z] for z in rectangles if less(u,z))
            if t and u in small:residual[d,u]=extra
            else:over=max(over,extra)
    baseline+=over*cap(m,n)
    if not t:return baseline
    # For each distinct small support, maximize its total residual jointly.
    best=None
    for h in profiles(m,n):
        faces=[u for u,actual,old in h]
        if 2<=len(t)<=4 and (faces.count(A),faces.count(D))!=r:continue
        cost=0
        for u,actual,old in h:
            budget=cap(*u)-sum(q[0] for q in old)
            if m==n==2 and B in faces and E in faces and u in (B,E):budget=1
            budget=min(budget,cap(*actual))
            if u==C:budget=min(budget,7)
            if u==E and A not in old:budget=min(budget,5-2*old.count(D))
            if u==E:
                cost+=max(i*residual[1,E]+j*residual[2,E]
                    for i in range(budget+1)for j in range(min(2,(budget-i)//2)+1)if i+j and (j or old) and (actual[0]>1 or not j) and (actual[1]>0 or not i))
            else:
                d=u[0]
                cost+=max(i*residual[d,u] for i in range(1,budget//d+1))
        best=cost if best is None else max(cost,best)
    assert best is not None
    return baseline+best

# The nonempty rows telescope by deleting one maximal gate at a time.
worst=0
penalty=0
assert penalty>=0
for t in types:
    a=p(t)
    expression=sum(x*a[i]for i,x in enumerate((alpha3,alpha4,alpha5),3))
    expression-=sum(price['x',i]*a[i] for i in (1,2,3))
    for r in ws(t):
        out=outgoing(t,r)
        for u in cells(t,6,4):
            if any(x==y and z>w for x,y,z,w in zip(t,t[1:],u,u[1:])):continue
            incoming=sum(price['p',t,d,z,r] for d,z in zip(t,u))
            credit=discount(tuple(z for d,z in zip(t,u) if d==1))
            gap=expression+credit+out-incoming-penalty
            if t:worst=max(worst,gap)
            else:root=gap

assert A3+LOSS>=0 and SCALE-LOSS-worst>0
assert all(price['x',i]==0 for i in (1,2,3))
print(SCALE-LOSS-worst,root,A3+LOSS)
assert (SCALE-LOSS-worst,root,A3+LOSS)==(999999492,-50721829458,7698564501)
