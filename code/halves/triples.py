import numpy as np
from itertools import combinations, product
n=8
# all maps d with d(i)!=i: encode choice c in 0..6, d(i)=c if c<i else c+1
idx=np.arange(7**8,dtype=np.int64)
D=np.empty((7**8,8),dtype=np.int8)
for i in range(8):
    c=(idx//7**i)%7
    D[:,i]=np.where(c<i,c,c+1)
q=np.zeros(7**8,dtype=np.int8)
for i,j in combinations(range(8),2):
    q+=((D[:,i]==j)&(D[:,j]==i))
s=np.zeros(7**8,dtype=np.int16); t=np.zeros(7**8,dtype=np.int16)
for T in combinations(range(8),3):
    a=np.zeros(7**8,dtype=np.int8)
    for i in T:
        a+=np.isin(D[:,i],T)
    s+=(a>=2); t+=(a==3)
rows=[(4,24,0),(3,19,2),(2,18,4),(1,21,6)]
ok=np.zeros(7**8,dtype=bool)
for u,ss,tt in rows: ok|=(q<=u)&(s<=ss)&(t<=tt)
print('undominated maps:',int((~ok).sum()))
for qq in range(5):
    sel=q==qq
    pts=set(zip(s[sel].tolist(),t[sel].tolist()))
    pareto=[p for p in pts if not any(o!=p and o[0]>=p[0] and o[1]>=p[1] for o in pts)]
    print(qq,sorted(pareto))
