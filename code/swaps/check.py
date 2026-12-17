"""Arity-profile certificate for order 16. Standard Python 3."""
from fractions import Fraction as F
from pathlib import Path
import json
if not __debug__: raise SystemExit("Assertions required")
def solve(m2,m3):
 var={};rows=[]
 def idx(k):
  if k not in var: var[k]=len(var)
  return var[k]
 def E(f,b=0): rows.append((0,f,b))
 def L(f,b=0): rows.append((-1,f,b))
 def A(p,q):return idx(('a',p,q))
 def U(p,q,j):return idx(('u',p,q,j))
 def V(p,q,j):return idx(('v',p,q,j))
 states=[(p,q) for p in range(9) for q in range((16-2*p)//3+1)]
 for p,q in states:
  g=16-2*p-3*q
  a=A(p,q)
  if p+q==0:E([(a,1)],1)
  if p+q==1:L([(a,1)],m2 if p else m3)
  incoming=[]
  if p:
   x=[(U(p-1,q,j),j) for j in range(2,g+3)]
   E([(a,-p)]+[(i,1) for i,j in x])
   incoming.extend(x)
  if q:
   x=[(V(p,q-1,j),j) for j in range(3,g+4)]
   E([(a,-q)]+[(i,1) for i,j in x])
   incoming.extend(x)
  if incoming:L([(a,-16)]+incoming)
  u=[(U(p,q,j),j) for j in range(2,g+1)]
  v=[(V(p,q,j),j) for j in range(3,g+1)]
  if u:L([(a,-13+p)]+[(i,1) for i,j in u])
  if v:L([(a,-80+q)]+[(i,1) for i,j in v])
  if p+q>=1:
   for z in range(2,g+1):
    L([(a,-g*(z-1))]+[(i,2) for i,j in u if j<=z]+[(i,3) for i,j in v if j<=z])
   if g>=3:
    L([(a,-g)]+[(i,4-j) for i,j in u+v if j<4])
   if g==10:
    L([(a,-36)]+[(i,6-j) for i,j in u+v if j<6])
 h=240-2*m2-3*m3
 X=min((14-h+d)*m2+(39-2*(h-d))*m3-3*(h-d)-15*d*(d-1)//2 for d in [0,h])
 d=F(240-h,16)
 cap=16*d*d+2*(6*d*d-(d**3-d)/3 if d>=9 else 82*d/3)-F(max(0,X),8)
 L([(A(p,q),F(3,2)**q) for p,q in states if p+q==2],cap)
 L([(A(p,q),p) for p,q in states if p+q==2], F((184-m3)*m2,2))
 L([(A(2,0),1)],m2*(m2-1)//2-max(0,2*m2-16))

 return rows, list(var)
def main():
 coeff={int(i):c for i,c in json.loads(Path(__file__).with_name('multipliers.json').read_text()).items()}
 rows,var=solve(13,67)
 assert all(0<=i<len(rows) for i in coeff)
 lhs=[0]*len(var)
 for i,(flag,row,b) in enumerate(rows):
  m=coeff.get(i,0)
  if flag<0: assert m>=0
  for j,z in row: lhs[j]+=m*z
 # Each antichain of one type has at most 120 possible single extensions.
 base=min(z for z,v in zip(lhs,var) if v[0]=='a')
 slack=min([0]+[z for z,v in zip(lhs,var) if v[0]!='a'])
 norm=base+120*slack
 assert norm>0
 print('Variables, constraints, nonzero multipliers',len(var),len(rows),len(coeff))
 print('Minimum antichain and extension coefficients',base,slack)
 print('Effective denominator',norm)
 out=[]
 for S in range(14):
  vals=[]
  for T in range((240-2*S)//3+1):
   cols,keys=solve(S,T)
   assert var==keys
   rhs=0
   for i,m in coeff.items():
    assert rows[i][:2]==cols[i][:2]
    rhs+=m*cols[i][2]
   vals.append((F(rhs,norm),T))
  q,t=max(vals);out.append((q,S,t))
  print('Swaps',S,'maximum bound',int(q),'at long count',t)
 v,s,t=max(out)
 print('Worst case',s,t,v,int(v))
 assert int(v)<=189426
if __name__=='__main__':main()
