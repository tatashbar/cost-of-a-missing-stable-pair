"""Integer regression checks for basis products, cycle counts and marked graphs."""
from functools import cache
from math import comb
import itertools
def mul(a,b):
 c=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def cyc(n):return [n*comb(n-i,i)//(n-i) for i in range(n//2+1)] if n>0 else [2]
@cache
def Q(n):
 if n<=0:return [1]
 if n<=3:return [1,n]
 if n==4:return [1,4,2]
 if n==5:return [1,5,5]
 return mul(Q(3),Q(n-3))
def coefficients(a,n):
 f=a[:]+[0]*3
 for i in range(len(a)):
  assert f[i]>=0,(a,n,i,f)
  for j,q in enumerate(Q(n-3*i)):
   if j:f[i+j]-=f[i]*q
 return f[:len(a)]
for n in range(1,121):
 for a in [cyc(n) if n>=3 else Q(n),Q(n)]+[mul(Q(i),Q(n-i)) for i in range(1,n//2+1)]:
  for d in (n,n-1,n-2):
   coefficients(a,d)
print('Basis products, nesting and cycles checked through 120 vertices')
assert __debug__
count=0
for f in range(7):
    edges=[(1<<a)|(1<<b)for a,b in itertools.combinations(range(f),2)]
    for mask in range(1<<len(edges)):
        E=[e for i,e in enumerate(edges) if mask>>i&1]
        p=sum(max(0,sum(e>>a&1 for e in E)-2)for a in range(f))
        poly=[0]*(f+1)
        for s in range(1<<f):
            if all(s&e!=e for e in E):poly[s.bit_count()]+=1
        coefficients(poly,f-p)
        count+=1
print('All simple labeled graphs through six vertices checked',count)
v=[1,120,2580,17592,50646,66120,42996,13704,1713]
g=coefficients(v[::-1],8)
assert g[:4]==[1713,0,8736,22953]
print('Irving-Leather coordinates',*g)
