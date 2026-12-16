"""Exact checks for two certificates. The analytic tail is from Abdul-Hadi,
Meeting times and an upper bound for the number of stable matchings, §§2-5.
See the accompanying note for the modified criterion.
"""
from fractions import Fraction as F
from functools import cache
from pathlib import Path
from itertools import accumulate
HERE=Path(__file__).resolve().parent
def test(ok,*detail):
    if not ok: raise ArithmeticError(detail)
unit=10**28
@cache
def exp_lo(z):
    test(z>0,'argument',z)
    n=z.numerator*unit//z.denominator
    x=unit
    for i in range(80,0,-1):
        x=unit+(n*x)//(unit*i)
    return x
def one(cost,amount):
    x,y=exp_lo(cost),exp_lo(amount)
    test((x-unit)*y>x*unit,'one',cost,amount)
def two(c1,c2,amount):
    x,y,z=map(exp_lo,(c1,c2,amount))
    test((x-unit)*(y-unit)*z>x*y*unit,'two',c1,c2,amount)
def inv_lo(z):
    ans=F(1)
    for t in range(27,0,-1):ans=1-z*ans/t
    test(0<ans<1,'exponential')
    return ans
def run(finite):
    rows=[list(map(int,x.split())) for x in (HERE/('sixteen.txt' if finite else 'universal.txt')).read_text().splitlines()]
    den=10**12
    V,W,*tail=[F(t,den) for t in rows.pop()]
    N=len(rows)
    test((N,finite) in ((100,False),(15,True)) and V>=W>=0)
    M=15 if finite else 300
    h,g,b=[[F(0)]+[F(row[j],den) for row in rows] for j in range(3)]
    if finite:
        test(not tail and all(len(row)==19 for row in rows))
        def R(i,s):
            return F(rows[i-1][s+2],den)
        for i in range(1,16):
            test(R(i,1)==R(i,4)==0 and all(R(i,s)<=R(i,s+1) for s in range(1,16)))
    else:
        C,=tail
        r=[F(0)]+[F(row[3],den) for row in rows]
        k=[0]+[row[4] for row in rows]
        test(C>0 and min(r)>=0 and min(k[1:])>=4)
        def R(i,s):
            return r[i]*max(0,s-k[i]) if i<=N else 0
        rho,delta,tau=F(414,1000),F(23,100),F(7,100)
        for i in range(N+1,M+1):
            h.append(C/(i*(i-1)))
            g.append(h[i]/2)
            b.append((rho*i-delta)*h[i])
    H=list(accumulate((i+1)*h[i]+b[i] for i in range(M+1)))
    G=list(accumulate(g))
    test(all(h[i]>=h[i+1] for i in range(1,M)) and h[M]>0)
    test(all(0<=g[i]<=h[i] and b[i]>=0 for i in range(1,M+1)))
    test(not any(g[1:3]+b[1:4]) and all(g[i]>=g[i+1] for i in range(3,M)))
    def A(i,s):
        fee=0 if s<5 or i>=4 else [(s-1)*V,2*V+(s-4)*W,W][i-1]
        return (h[i]-g[i])*(s-max(4,i+1))+G[i-1]-b[i]-R(i,s)-fee
    count=0
    if finite:
        for s in range(4,17):
            z=[0]+[A(i,s) for i in range(1,s)]
            for i in range(1,s):
                for j in range(i,s):
                    for u in range(1,i+1):
                        for v in range(1,min(j,s-u)+1):
                            low,high=sorted([u,v])
                            f=(V if low==1 else W if low==2 else 0) if high>=4 else 0
                            test(z[i]+z[j]+f>=G[u-1]+G[v-1],'direct',i,j,u,v,s)
                            count+=1
    else:
        for s in range(4,2*N+3):
            B=G[s//2-1]+G[(s+1)//2-1]
            U=G[s-2]-V
            T=G[s-3]-W
            for i in range(1,min(N,s-1)+1):
                bound=max(B,U,T)/2
                if s>=8 and 2*i<s:
                    bound=max(G[i-1],U-B/2,T-B/2)
                    if i>=3:bound=max(bound,G[i-1]+G[s-i-1]-B/2)
                test(A(i,s)>=bound,'prefix',i,s)
                count+=1
        for i in range(1,N+1):
            slope=V if i==1 else W if i==2 else 0
            test(h[i]-g[i]-r[i]-slope>=g[N+1]/2,'slope',i)
        test(G[N]>=2*b[N+1]+C/(2*N) and rho*N>=2*delta and g[N]>=h[2*N+1])
        for i in range(N+1,2*N+1):
            for j in range(3,N+1):
                test((2*j-i-1)*g[i]+G[i-1]-G[j-1]>=b[i],'cross',i,j)
                count+=1
        test((1+rho)**2<2 and (1+rho)*(1+2*delta)>2)
        test(2*N*(N-1)>=((1+rho)*N-F(1,2)-delta)**2)
        test((1+rho)*C>=2+tau and (1-delta)*C*N>=2+tau*(N+2) and (1-delta)*C>tau)
        guard=F(1759,10000)
        log2hi=F(693148,10**6)
        test(exp_lo(log2hi)>2*unit and (inv_lo(guard)*F(200,193))**200*F(386,7)**7>1)
        two(2*h[N+1],2*h[N+1],2*H[N+1]+h[1]+h[2]+guard-log2hi)
        one(2*h[N+1],H[N+1]+h[2]-V+W)
    test(exp_lo(2*h[1])>2*unit and 10*h[3]<=1 and h[1]-h[2]>=V-W)
    for i in range(2,N+1+int(not finite)):
        one(2*h[i],H[i]+h[2])
    one(2*h[1]+h[2],3*h[1]-h[2])
    one(h[1],4*h[1]-V+W)
    one(h[2],H[2]+2*h[1]+h[2]-V+W)
    parents=singles=0
    for a in range(3,M+1):
        last=not finite and a==M
        for c in range(2,min(a-1,N)+1):
            price=h[c]+(0 if last else h[a-1]+7*h[a]/4)
            two(2*h[a],price,H[a]+H[c]+h[1]+h[2]+R(c-1,a-1)+R(c,a))
            parents+=1
            if c>=3:
                one(h[c]+(0 if last else h[a-1]+h[a]),H[c]+2*h[1]+h[2]+R(c,a-1)-V+W)
                singles+=1
    print('PASS', 'sixteen' if finite else 'universal', 'support', count, 'parent', parents,'singleton',singles)
    total=sum(h[1:N+1])+(0 if finite else C/N)
    if not finite:
        test(F('2.586559')*inv_lo(total)>1)
        print('Sum',total,'base < 2.586559')
    upper=inv_lo(sum(h[1:16]))**(-16)
    print('At order sixteen, at most',(upper.numerator-1)//upper.denominator)
    if finite:
        test(upper<905427)
        for m in (123,124):
            d,left=divmod(m-16,16)
            z=sum(h[1:d+1])+left*h[d+1]/16
            limit=inv_lo(z)**(-16)
            print('At most',m,'stable pairs at n=16, upper bound',(limit.numerator-1)//limit.denominator)
            if m==123:test(limit<195472)
if __name__=='__main__':
    run(True)
    run(False)
