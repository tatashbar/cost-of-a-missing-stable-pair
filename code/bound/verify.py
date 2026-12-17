"""Exact upper-bound certificate. Run python3 verify.py with assertions enabled."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from account import (Q,h,g,b,r,k,G,H,K,D,N,M,V,C,unit,mu,nu,big,phi,R,credit,
                     need,role,top,accumulate,five,double)
from linkcheck import lo,hi,check
if not __debug__: raise RuntimeError("Run without -O.")
base=Q('2.504227622')
# numerical comparisons used in the text of Section 13
assert Q('0.133')+Q('0.01575')<Q('0.20265')  # payment for a double link or an assigned output
assert Q('1.19')+1/(1+Q('1.19'))<Q('1.69')<Q('0.656')/Q('0.344')  # w+1/(1+w) increases for w>0
grid=10**25
def lower(x):
    # Lower bound on grid * exp(x/unit), for nonnegative x.
    assert x>=0
    t=x.numerator*grid//(x.denominator*unit*32)
    val=grid
    for j in range(24,0,-1):val=grid+val*t//(grid*j)
    for _ in range(5):val=val*val//grid
    return val
def pays(x,z,a=0):
    # L(x) + optional L(2 h_a) <= z in scaled input units.
    w=lower(x)
    left,right=(w-grid)*lower(z),w*grid
    if a:left*=ex[a]-grid;right*=ex[a]
    return left>right

check()
ex=[lower(2*x) for x in h]
m=10**12
import checkfive
checkfive.check(five)
assert K==9 and D==39 and N==196 and C==1418*m
assert double==20265*10**10 and h[1]-h[2]>=double and h[3]<=8891*10**10
assert 2*top<=V<=75*m and 346570*m<=1000*h[1]<=346580*m and ex[1]>2*grid
assert 1439*m<=10*h[2]<=1445*m and h[3]<=94*m and h[4]<=62*m
assert pays(2*h[2],2*h[1]+4*h[2]+117*m)
a,c=Q(h[1],unit),Q(h[2],unit)
assert (1-hi(-a-c))**2*lo(-Q('.16'))>(1-lo(-2*a))*(1-lo(-2*c))
assert g[1]==g[2]==b[1]==b[2]==b[3]==0
for i in range(1,N+1):
    assert h[i]>=h[i+1]>0 and 0<=g[i]<=h[i] and b[i]>=0 and r[i]>=0
    assert (i<3 or g[i]>=g[i+1]) and (i<2 or 5*h[i]<=9*h[i+1])
    assert k[i]>=4 and (i>5 or k[i]>=K+1) and k[i]<=2*N+2
    assert 2*(h[i]-g[i]-r[i])>=g[N+1]
    assert 0<=mu[i]<=g[i] and 0<=nu[i]<=g[i-1] and big[i]>=0
assert mu[K]==g[K] and nu[K+1]==g[K] and 5*(N+2)<=9*N
assert role('I',2)==117*m
assert hi(Q('.34658'))<Q('1.5') and Q('1.5')*Q('.2926')<1
assert hi(Q('.42158'))<Q('1.525') and lo(-Q('.42158'))>Q('.656')
assert lo(-Q('.1463'))>Q('.863') and Q('.525')*Q('.137')<Q('.075') and Q('.525')*Q('1.8')<1
assert lo(-Q('.2926'))>Q('.7463') and lo(-Q('.49288'))>Q('.60')
assert Q('.7463')*Q('.60')>Q('.447') and Q('.7463')**2*(1+Q('.7463'))/2>Q('.447')
assert hi(Q('.532'))<Q('1.703')<2*Q('.447')*Q('.656')/Q('.344')
print('Link, second-event, sign and junction checks passed.')

# The state holds the type and the multiset of arrival indices of unmet labels.
def types(q,i,s):
    if i==1:return ['A'] if s==2 else ['C','T'] if s==3 else ['O']
    if i==2 and q=='A':return ['P' if s==3 else 'F' if s==4 else 'S']
    if i==3 and q=='F':return ['L' if s>=5 else 'D']
    return [q]
for s in range(5,K+1):
    for u in range(1,s):
        for v in range(1,s+1-u):assert phi[s,u]+phi[s,v]<=0
states={('-',()):0}
edges=stops=exits=0
for i in range(1,K+1):
    new={}
    for (q,w),old in states.items():
        p=i+len(w)
        for z in types(q,i,K+1):
            for d in range(i,K+1):
                prev=R(i-1,p) if i==d else 0
                assert old+big[i]>=need(z,d)+prev,('exit',i,q,w,z,d)
                exits+=1
        for s in range(max(p,i+1),K+1):
            if q=='C' and i==2 and s==3:continue
            pool=w+(i,)*(s-p)
            for u in set(pool):
                rest=list(pool);rest.remove(u)
                val=old+(V if q=='C' and i==2 and s==4 else 0)
                if s>=5:
                    val+=(s-max(4,i+1))*(h[i]-g[i])+G[i-1]-G[u-1]-b[i]+phi[s,u]
                    if q=='F' and i==3 and s==5:val+=top
                if s==5:
                    assert (q,i,w,u) in five,('five-label key missing',q,i,w,u)
                    val+=five[q,i,w,u]
                for z in types(q,i,s):
                    state=z,tuple(rest)
                    new[state]=min(new.get(state,val),val)
                    edges+=1
    for (z,w),val in new.items():
        s=i+len(w)+1
        refund=sum(G[i]-G[u-1]-mu[i]-(nu[i] if u<i else 0) for u in w)
        cost=need(z,i)+R(i,s)+R(i-1,s-w.count(i))
        assert val+refund>=cost,('stop',z,i,w,val+refund-cost)
        stops+=1
    states=new
print('Prefix checks passed.',edges,'transitions,',stops,'stops,',exits,'exits.')

count=0
for s in range(K+1,2*N+3):
    q=max(G[s//2-1]+G[(s+1)//2-1],G[s-2])
    for i in range(1,min(N+1,s)):
        assert 2*((s-max(4,i+1))*(h[i]-g[i])+G[i-1]-b[i]-R(i,s)-big[i])>=q,(i,s)
        count+=1
rho,delta=Q('.414'),Q('.23')
assert rho*(N+1)>2*delta and G[N]>=2*b[N+1]+Q(C,2*N) and g[N]>=h[2*N+1]
assert (1+rho)**2<2 and (1+rho)*(1+2*delta)>2
assert 2*N*(N-1)>=((1+rho)*N-Q('.5')-delta)**2
for i in range(N+1,2*N+1):
    for j in range(3,N+1):
        assert (2*j-i-1)*h[i]/2+G[i-1]-G[j-1]>=b[i],(i,j)
assert (1+rho)*C>=2*unit and (1-delta)*C*N>=2*unit
print('Support checks passed.',count,'large support rows and',N*(N-2),'tail rows.')

for i in range(2,N+2):
    assert pays(2*h[i],H[i]+h[2]+role('I',i)),('initial',i)
    for q,z in [('P',379),('C',360),('O',560)]:
        assert pays(2*h[i],H[i]+role(q,i)+z*m),(q,i)
    assert role('C',i)>=-190*m
assert h[1]-h[2]>=190*m and 2*h[1]+h[2]-h[3]>=739*m
assert 2*h[1]+h[2]>=560*m+double and 4*h[1]-V>=2*h[1]+double
assert 1-hi(-3*c)>(1-lo(-2*c))*hi(Q(560*m-h[1],unit))
# One or two stopping children.
stop=3*h[1]-h[2]-117*m+role('P',2)
assert pays(2*h[1]+h[2],stop)
# Extra comparisons for the child payments at second support four.
assert V<=75*m and h[1]-h[2]>=200*m
assert hi(Q('.34658')/2)<Q('1.19') and Q('1.69')<Q('.656')/Q('.344')
assert lo(-Q('.59058'))>Q(6,11) and lo(-Q('.289'))>Q('.749')
assert hi(Q('.15'))<Q(6,5)
for count in (1,2):
    assert hi(Q('.075')*count)-1<Q('.749')*(1-hi(-Q('.125')*count))
    assert Q(5,6)*(hi(Q('.1125')*count)-1)<Q('.749')*(1-hi(-Q('.20')*count))
mixed=stop+H[2]+h[1]+h[2]+role('C',2)-379*m-2*V
assert pays(h[1]+h[2]+h[4],Q(mixed,2))
assert pays(h[1]+h[2],Q(mixed+130*m,2))
assert H[4]-190*m>=H[3] and role('C',3)>=0
assert pays(h[1]+Q(h[2],2),Q(stop+H[3]+h[1]+h[2]-379*m-2*V,2))

j=N+1
assert pays(2*h[j],H[j]+h[2]+role('O',j))
assert pays(2*h[j],2*H[j]+h[2]-h[j]+role('C',j)+role('P',j),j)
print('Degree and infinite continuation checks passed.')
pairs=0
for t in range(2,N+1):
    for y in range(t+1,M+1):
        x=h[t] if y==M else h[t]+h[y-1]
        z=H[t]+2*h[1]+h[2]+credit(t,y)
        assert pays(x,z+role('O',t)),('singleton',t,y)
        assert pays(x,z+role('C',t)+H[y]+role('P',y)-h[y],y),('parent',t,y)
        pairs+=1
print('Parent and singleton checks passed for',pairs,'pairs each.')
W=list(accumulate(h[:N+1]))
for d,n,J in ((1,2,2),(2,4,7),(3,4,10),(7,8,268),(15,16,195472)):
    assert lower(n*W[d])>=grid*J
S=Q(W[N],unit)+Q(C,N*unit)
assert lower(S*unit)>grid*Q('2.2801') and base*lo(-S)>1 and base<Q('2.5268651')
print('Five necessary conditions and the base comparison passed.')
print('N =',N,'K =',K,'D =',D,'W(infinity) =',S)
print('exp(W(infinity)) <',base,'by rational comparison. All checks passed.')
