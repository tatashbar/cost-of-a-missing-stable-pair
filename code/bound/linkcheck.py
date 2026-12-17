from fractions import Fraction as Q
from math import factorial
from itertools import combinations_with_replacement

if not __debug__: raise RuntimeError("Use assertions.")

def lo(x):
    return sum(x**j/factorial(j) for j in range(22))
def hi(x):
    assert lo(-x) > 0
    return 1/lo(-x)
def up(x):
    return Q(1+(hi(x)*10**6//1),10**6)
def down(x):
    return Q(lo(x)*10**6//1,10**6)
def positive(f,a,b,n,parts=4):
    for j in range(parts):
        u,v=[a+(b-a)*i/parts for i in (j,j+1)]
        vals=[(1+k)**n*f((u+v*k)/(1+k)) for k in range(n+1)]
        coeff=[0]*(n+1)
        basis=[1]
        for k in range(n+1):
            for i,c in enumerate(basis):
                coeff[i]+=c*vals[0]/factorial(k)
            vals=[y-x for x,y in zip(vals,vals[1:])]
            basis=[x-k*y for x,y in zip([0]+basis,basis+[0])]
        assert min(coeff)>0,(u,v,coeff)
    return True

def check():
    H0=list(map(Q,['.1445','.094','.062']))
    T0=list(map(Q,['.117','.120','.133']))
    h=Q('.1439')
    eps=T0[0]
    pairs=list(combinations_with_replacement(range(3),2))
    H=[(H0[a]+H0[b])/2 for a,b in pairs]
    t=[(T0[a]+T0[b])/2 for a,b in pairs]
    alpha=Q('1.06967')
    d=[1/alpha**3]+[up(z-Q('.34657')) for z in H[1:]]
    D0=d[0]
    s0,s1=Q('.749'),Q('.60')
    fee=Q('.04')
    assert (1-hi(-h-H0[1]))**2>hi(fee)*(1-lo(-2*h))*(1-lo(-2*H0[1]))
    assert d==sorted(d,reverse=True) and s0<lo(-2*H[0]) and s1<lo(-H[0]-Q('.34658'))
    assert hi(-2*h)<Q('.75')
    for k in range(5):
        p=2*H[0]+k*(Q('.08891')-H[0])/2
        assert 1+lo(-p)>Q('1.5')*hi(Q('.15')+k*Q('.05265')/4)
    for i in range(6):
        assert hi(H[i]-Q('.34657'))<d[i]
        k=sum(x!=0 for x in pairs[i])
        j=[0,1,3][k]
        c,l=d[i],d[j]
        assert c*hi(Q(5,3)*(t[i]+k*Q('.01575')))<1
        assert 1/c-1<Q(7,3)*(1/l-1)
        assert Q(7,3)*lo(-H[i]-H[j]-2*H[0])*c*(1-l)>1-c
    assert Q('.32')>2*max(t)+2*Q('.01575')
    assert Q(14,15)*Q('.19')+Q('.224')>2*max(t)+4*Q('.01575')
    assert hi(Q('.19'))*D0<1 and 3*s0*s1>hi(Q('.19'))
    assert Q(14,15)*Q('.19')+Q('.096')>2*max(t)
    J=hi(eps)
    assert (1+s0*(1-D0*J))>hi(eps/2)
    assert J-1<(s0+s0**2+s0**3)*(1-D0*J)
    assert J-1<s0*(1-D0*J)+s0**2*(1-D0**2*J)
    for i,j in combinations_with_replacement(range(6),2):
        if i==j==0: continue
        D,E=d[i],d[j]
        r=down(-H[i]-H[j])
        for s in (s0,s1):
            A=r*s
            T=t[i]+t[j]-(fee/2 if i<3 else 0)-(Q('.048') if s==s1 else 0)
            beta=up(5*T/12)
            B=beta**4
            assert 0<A<1 and D*E*B<1 and beta**3*D0**2<1
            def poly(w,second=False):
                W=w**3
                if second:
                    k=-2*(1+s)*(D0*W-1)
                    g=2*s*(1-D0**2*W)-k
                else:
                    g,k=W-1,(1+s)*(1-D0*W)
                def C(c):
                    return g-(g+k)*A**2*c+k*A*(1+c)/2
                L=g-(g+k)*A**2+k*A
                R=g-(g+k)*A**2*D*E+k*A*(D+E)/2
                return 4*B*w**4*C(D)*C(E)-(L*w**4+R*B)**2
            positive(poly,Q(1),alpha,14)
            if beta>alpha:
                assert D*B<alpha**4
                positive(lambda w:poly(w,True),alpha,beta,14)
            if i==0:
                C=r*(1-Q('.75'))*(1-D0*J)/(1-r)
                beta=up(5*T/21)
                B=beta**7
                a=Q(1)+C/3-C*C/9
                assert a**3<1+C and 1+C>D0*beta**3
                if a>=beta:continue
                assert a**7>E*B
                def flat(w):
                    return s*A*(w**7-E*B)*(1-D0*w**3+C)-(B-w**7)*(w**3-1-C)
                positive(flat,a,beta,10)
    print('Link checks passed for 20 nonflat output pairs and 5 pairs with a flat neighbor.')

if __name__=='__main__':check()
