"""Run with Python 3. Optional --generate requires SciPy and NumPy."""
import sys
from pathlib import Path
from fractions import Fraction as F
def check():
 nm=[]; ab=[];rhs=[]
 def new(k): r=len(nm);nm.append(k);return r
 def add(d,b=0):ab.append(d);rhs.append(b)
 def eq(d,b=0):add(d,b);add({k:-x for k,x in d.items()},-b)
 P={};Y={};I={};R={}
 for i in range(1,12):
  for s in range(i+1,13):
   I[i,s]=new(('I',i,s))
   for s2 in range(s,13):P[i,s,s2]=new(('P',i,s,s2))
   for u in range(1,i+1):Y[i,u,s]=new(('Y',i,u,s))
 for s in range(2,13):
  for u in range(1,s):
   for v in range(u,s-u+1):R[u,v,s]=new(('R',u,v,s))
 for i,s in I:
  eq({I[i,s]:-1,**{v:1 for (j,u,t),v in Y.items() if (i,s)==(j,t)}})
  if i>1:eq({I[i,s]:-1,**{v:1 for (j,z,t),v in P.items() if (i-1,s)==(j,t)}})
  add({I[i,s]:-1,**{v:1 for (j,z,t),v in P.items() if (i,s)==(j,z)}})
 for s in range(2,13):
  for u in range(1,s):
   eq({**{v:-1 for (j,a,t),v in Y.items() if (u,s)==(a,t)},**{v:int(a==u)+int(b==u) for (a,b,t),v in R.items() if t==s}})
 for u in range(1,12):
  for r in range(u+1,13):
   d={v:1 for (i,a,s),v in Y.items() if a==u and s<=r}
   if u>1:d.update({v:z-s for (i,z,s),v in P.items() if i==u-1 and s<=r})
   else:d.update({v:1-s for (i,s),v in I.items() if i==1 and s<=r})
   add(d)
 add({v:1 for (i,s),v in I.items() if i==1},24)
 C={s:new(('C',s)) for s in range(2,13)};G={s:new(('G',s)) for s in range(2,13)}
 for s in C:
  add({C[s]:4,**{v:-1 for (i,t),v in I.items()if t==s}})
  add({G[s]:1,C[s]:-1})
  if s<4:add({G[s]:1})
 # prefix coloring: given j, k chains; G caps by # occupied chains as each chain has capacity (j choose2).
 chains=[0,0,1,2,5,10,15,21,28,36,45,55,66]
 for j in range(4,13):
  a=chains[j];add({**{G[s]:a for s in G if s<=j}, **{C[s]:2-a for s in C if s<=j}})

 c={G[s]:14-s for s in G}
 out=Path(__file__).with_name('dual12.txt')
 if '--generate' in sys.argv:
  import numpy as np
  from scipy.optimize import linprog
  from scipy.sparse import coo_matrix
  r=np.zeros(len(nm))
  for k,z in c.items(): r[k]=-z
  e=[(i,j,v) for i,a in enumerate(ab) for j,v in a.items()]
  a,b,x=zip(*e)
  A=coo_matrix((x,(a,b)),(len(ab),len(nm))).tocsr()
  z=linprog(r,A,rhs)
  assert z.success
  y=[F(float(-v)).limit_denominator(10000000) for v in z.ineqlin.marginals]
  out.write_text(''.join(f'{i} {v}\n' for i,v in enumerate(y) if v))
 y=dict((int(i), F(x)) for i,x in (l.split() for l in out.read_text().splitlines()))
 lhs=[0]*len(nm)
 cap=0
 for i,x in y.items():
  assert x>=0 and 0<=i<len(ab)
  cap+=rhs[i]*x
  for j,v in ab[i].items():lhs[j]+=v*x
 for j,z in enumerate(lhs):assert z>=c.get(j,0), (nm[j],z)
 print(len(nm),len(ab),len(y),cap)
 assert cap<333
 for b1 in [109,110]:
  b2=b1*332//12
  b3=b2*18//5
  full=243+81*b1+27*b2+9*b3
  short=2*(81+27*118+9*(118*332//12)+3*(118*332//12*18//5)+(118*332//12*18//5*3//4))
  print('b1, b2, b3, J5, Jshort',b1,b2,b3,full,short)
  assert max(full,short)<190112
check()
