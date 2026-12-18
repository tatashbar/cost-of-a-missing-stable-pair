from math import isqrt
def root(n):return 0 if n==0 else isqrt(n-1)+1

def satflow(R,tags):
 from check import term,Form,W,histogram
 from math import comb
 from collections import defaultdict
 ins=defaultdict(list)
 for b in tags:
    n=14-b
    cap=comb(n,2)
    C=comb(n-1,2)
    for z in range(cap+1):
        t=min(z,C,2*C+1-z)
        iset=[('flow',b,z,y)for y in range(t+1)]
        if not iset:continue
        out=R.get(('eq','out',b,z),{})
        if iset[0] not in out:continue
        h=[term('h',b,z,i)if i<=z else Form()for i in range(n)]
        q=h[-1]
        u=term('u',b,z)
        ep=term('ep',b,z)
        for y,v in enumerate(iset):
            a=min(n-1,n-root(max(0,2*(z-y)-1)))
            ins[b+1,y].append((v,a))
        if z<n-1:continue
        for l in range(0,n-2,2):
            e=Form({v:min(n,max(0,z-y-l//2))for y,v in enumerate(iset)})
            e=e+n*ep-2*q
            for j in range(l):e=e+(2*(l//2-j//2))*h[j]
            R['gq',b,z,l]=e
 for (b,y),vals in ins.items():
    if y>=13-b:
        R['gp',b,y]=Form(dict(vals))-2*term('h',b,y,13-b)
 for b in range(1,13):
    s=14-b
    q=histogram(b)[s-1]
    for k in range(1,b+1):R['sat3',b,k]=histogram(b-k)[s-1]+k*(k+1)*W(b)-(k+1)*q
 return R
def active_rows(m,tags=range(5)):
 from check import term,Form,W,dot,comb
 import active
 R={}
 for b in tags:
    n=14-b
    Z=range(comb(n,2)+1)
    if m<120:
        R['long',b]=2*(120-m)*13*(12-b)*W()-sum((term('a',b,z)for z in Z),Form())
    for z in Z:
        e=term('u',b,z)
        h=[term('h',b,z,i)if i<=z else Form()for i in range(n)]
        B=[term('w',b,z,j) if j<n-3 and j<z else Form()for j in range(n-1)]
        a=term('a',b,z) if m<120 else Form()
        for r in range(3,min(n-3,6)):
          v,nt=active.best(n,n//2,r)
          T=-nt
          if z<2*T:continue
          D=B[r]-B[1]+(r-1)*(n-2)*z*e
          def corr(d):
            if d==0:return (r-1)*z-2*sum(T-i for i in range(2,r+1))
            if d>r:return 0
            # Truncating p_d at T pays for all but at most T-d gap witnesses.
            return (r-d)*(z-d)-(T-d if d>=2 else 0)-2*sum(T-i for i in range(d+1,r+1))
          co=(T-1)*(1+(z<=comb(n-3,2)+2*T-3))
          R['active',b,z,r]=D-2*v*e-dot(h,corr)+co*a
 return R
