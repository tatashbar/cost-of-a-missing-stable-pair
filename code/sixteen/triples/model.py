"""Signed rows for extended windows. All coefficients are integers or fractions."""
import sys
from pathlib import Path
from collections import defaultdict
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'windows'))  # check.py and examples.py of sixteen/windows
sys.path.insert(0,str(here))
from check import up,term,W,Form,F,comb,joint,objective,upper_bound
from saturation import satflow,active_rows
def flow(R,m,L,tags):
 for b in tags:
    n=14-b
    cap=comb(n,2)
    C=comb(n-1,2)
    S=2*C+1
    A=joint(n-1)
    de=defaultdict(dict)
    inlet=defaultdict(dict)
    E=Form()
    for z in range(cap+1):
        u=term('u',b,z)
        t=min(z,C,S-z)
        Z=('eq','out',b,z)
        R[Z]=2*u
        R[Z][('ep',b,z)]=-1
        D={}
        for y in range(t+1):
            x=('flow',b,z,y)
            R[Z][x]=-1
            inlet[y][x]=-1
            D[y]=x
        tx=term('pen',b,z)
        E+=tx
        for h in range(1,n):
            for q in [0,1]:
                r=sum(((h-i)*term('h',b,z,i)for i in range(min(h,z+1))),Form())*(2 if q else 4)+tx
                if 2*h<=1+z-t:continue
                for y in range(max(q*(1+A//2),z-2*h+2),t+1):
                    r[D[y]]=-(2*h-1-z+y)
                R['min',b,z,h,q]=r
        for y in range(A//2+1,t+1):
            # large child -> other <= A-y
            r=Form({('ep',b,z):1})
            for i in range(y,t+1):r[D[i]]=-1
            for i in range(max(0,A-y+1)):r[D[i]]=1
            R['sib',b,z,y]=r
    R['pen',b]=F(64*(120-m),3)*W()-E
    for y in range(C+1):
        Z=('eq','in',b,y)
        R[Z]=2*term('u',b+1,y)
        R[Z].update(inlet[y])
 return R

def extra(R,m,tags):
 for b in tags:
    n=14-b
    C=comb(n-1,2)
    for z in range(comb(n,2)+1):
        u=term('u',b,z)
        t=min(z,C,2*C+1-z)
        for j in range(1,n-1):
            K=sum(((j-d)*term('h',b,z,d) for d in range(min(j,z+1))),Form())
            h=max(min(4*z,2*z+a*(a+1)//4-max(0,a-n),(n-1)*a)-j*a for a in range(2*n+1))
            R['bip',b,z,j]=(h+2*n*j-4*z)*u-2*K
        if b>=6:continue
        for r in (1,2,3,4):
            threshold=(z+comb(n-r-1,2)-r)//2+1
            for j in range(r+1,n):
                a=max(threshold,z-2*j+2,0)
                if a>t or a>joint(n-1)//2:continue
                f=sum((2*(j-i)*(1+(i<r))*term('h',b,z,i)for i in range(min(j,z+1))),Form())
                f+=term('pen',b,z)
                for y in range(a,t+1):f['flow',b,z,y]=-(2*j-1-z+y)
                R['repeat',b,z,r,j]=f
 return R

def model(m):
 assert m in (117,118,119,120)
 R=flow(up(m),m,7,range(6))
 extra(R,m,range(7))
 satflow(R,range(6))
 R.update(active_rows(m))
 return R
