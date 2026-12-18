"""Exact upper-bound certificate. Run python3 verify.py with assertions enabled."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from account import (Q,h,g,b,r,k,G,H,K,D,N,M,V,C,unit,mu,nu,big,phi,R,credit,
                     need,role,top,accumulate,five,double,six)
from linkcheck import lo,hi,check,check_double
if not __debug__: raise RuntimeError("Run without -O.")
base=Q('2.475842407')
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
check_double(h,unit)
from account import W0
import checkplus, payments, checkcash, chaincheck
chaincheck.check_chain()
payments.check_common()
checkplus.check()
ex=[lower(2*x) for x in h]
m=10**12
import checkfive
checkfive.check(five)
import checkdeep
checkdeep.check(six)
def five_bounds():
    assert 2*(h[1]-h[2])>=413*m and h[1]-h[3]>=257*m and 2*h[1]-h[3]-h[2]>=463*m
    assert 2*h[1]-h[2]-h[3]>=464*m and 3*h[2]+h[3]<=509*m
    assert Q('.139904')-Q('.08918')>Q('.05')
    assert 2*(Q('.13994')+Q('.08918'))==Q('.45824')
    for j in range(3):
        assert 340+80*j+4*165==4*(250+20*j)
        assert 240+80*j+4*165==4*(225+20*j)
        assert 536+44*j+4*165==4*(299+11*j)
    assert h[3]-h[4]>=30*m and h[2]-h[3]>=50*m
    assert Q('.34657')-(Q('.13994')+Q('.08918'))/2>=Q('.232')
    assert 2*Q('.34657')-Q('.13994')-(Q('.13994')+Q('.08918'))/2>=Q('.438')
    assert Q('.34657')-Q('.13994')>=Q('.206')
    for i,u,f in [(4,585,2480),(5,420,2640),(6,320,2730)]:
        assert h[1]>=(u+f+400)*10**11
    assert 4*2730>=2*(2730+400)
    assert 1200==4*300 and 800==4*200
    assert 2400+4*1825<10000 and 2*15746+2*18250<=66000+2000
    assert 2*15746+14750+18250<=66000
    assert 2*(1475+1825)==6600 and 1825-1475==350
    assert 2*(1825+75)==3800 and 4*50==200 and 4*875==3500
    assert Q('.08918')-Q('.0585')>=Q('.03')
    from linkcheck import fees,extra
    for fee,inc,total in zip(fees[1:],extra[1:],(1475,1705,1805,1825)):
        assert fee+inc==Q(total,10000) and inc<=Q('.0075')
    rows=[('.55976','.413','.413','.30'),('.55976','.413','.206','.20'),
                    ('.45824','.463','.257','.25'),('.43324','.463','.282','.27'),
                    ('.40824','.463','.307','.29'),('.509','.438','.232','.225'),
                    ('.484','.438','.257','.245'),('.459','.438','.282','.265'),
                    ('.35824','.513','.307','.299'),('.34324','.513','.322','.310'),
                    ('.32824','.513','.337','.321')]
    # Raise both omission discounts for linked outputs with a fourth change.
    for j,(p,c,d,z) in enumerate(rows[2:]):
        short=3<=j<6
        for l in range(1,2 if short else 3):
            step=Q('.015')*l
            rows.append((Q(p)-2*step,Q(c)+step,Q(d)+step,
                         Q(z)+(Q('.005') if short else Q('.00875')*l)))
    from payments import increments
    for a4 in range(3):
        for b4 in range(3):
            for l in range(3):
                q=increments[a4][b4][l]
                assert l==0 or q>=increments[a4][b4][l-1]
                assert 4*(299+11*a4)==536+44*a4+660
                rows.append((Q(35824-1500*(a4+b4+2*l),100000),
                             Q(513+15*(b4+l),1000),Q(307+15*(a4+l),1000),
                             Q(1196+44*a4+35*l+q,4000)))
    for p,c,d,z in rows:
        r,C,D=lo(-Q(p)),hi(-Q(c)),hi(-Q(d))
        t,u=lo(Q(z)),hi(Q(z))
        assert 0<r<1 and u*max(C,D)<1
        assert 4*(1-r*C)*(1-r*D)*t>((1-r)+(1-r*C*D)*u)**2
five_bounds()
assert K==9 and N>=50 and C==1430*m
assert double==20244*10**10 and h[1]-h[2]>=double and h[3]<=8918*10**10
assert 2*top==W0==20*m and 60*m<=V<=190*m and 346570*m<=1000*h[1]<=346580*m and ex[1]>2*grid
assert 139904*m<=1000*h[2]<=139940*m and h[3]<=94*m and h[4]<=62*m
assert 89120*m<=1000*h[3]<=89180*m and 550*m<=10*h[4]<=585*m
assert 40*m<=h[5]<=42*m and h[6]<=32*m
from linkcheck import J
assert J(0,2)>=Q('.097') and all(J(i,j)>=0 for i in range(5) for j in range(i,5))
assert pays(2*h[2],2*h[1]+4*h[2]+15746*10**10)
a,c=Q(h[1],unit),Q(h[2],unit)
assert (1-hi(-a-c))**2*lo(-Q('.16'))>(1-lo(-2*a))*(1-lo(-2*c))
assert g[1]==g[2]==b[1]==b[2]==b[3]==0
for i in range(1,N+1):
    assert h[i]>=h[i+1]>0 and 0<=g[i]<=h[i] and b[i]>=0 and r[i]>=0
    assert (i<14 or g[i]>=g[i+1]) and (i<2 or 5*h[i]<=9*h[i+1])
    assert k[i]>=4 and (i>5 or k[i]>=K+1) and k[i]<=2*N+2
    assert 2*(h[i]-g[i]-r[i])>=g[N+1]
    assert mu[i]==g[i] and nu[i]==g[i-1] and (i<K or big[i]==0)
assert mu[K]==g[K] and nu[K+1]==g[K] and 5*(N+2)<=9*N
assert role('I',2)<=15746*10**10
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
    if i==3 and q=='F':return ['L5' if s==5 else 'L' if s>=6 else 'D']
    return [q]
for s in range(5,K+1):
    for u in range(1,s):
        for v in range(1,s+1-u):assert phi[s,u]+phi[s,v]<=0
from account import large,ZMAX
from rank import paired,remember
assert N>ZMAX==32 and all((i==K or r[i]==0) and 2*h[i]>=g[16] for i in range(1,K+1))
for t in range(2,K+1):
    for y in range(t+1,ZMAX+1):assert credit(t,y)>=credit(t,y-1)

states={('-',()):0}
edges=stops=exits=0
for i in range(1,K+1):
    new={}
    for (q,w),old in states.items():
        p=i+len(w)
        for z in types(q,i,K+1):
            assert old+sum(big[i:K])>=need(z,K),('long',i,q,w,z)
            for d in range(i,K+1):
                cash=old+sum(G[i-1]-G[u-1] for u in w[d-i+1:])-need(z,d)
                if i==d:
                    assert cash+large(i,d)>=credit(d,p+1),('exit',i,q,w,z,d)
                else:
                    cash+=sum(large(j,d) for j in range(i,d-1))
                    remember(d,cash)
                    for y in range(d+1,ZMAX+1):
                        assert cash+large(d-1,d,y-1)+large(d,d,y)>=credit(d,y),('exit',i,q,w,z,d,y)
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
                name='L' if q=='L5' else q
                if s==5:
                    assert (name,i,w,u) in five,('key missing in five.txt',name,i,w,u)
                    val+=five[name,i,w,u]
                if s==6:
                    assert (name,i,w,u) in six,('key missing in six.txt',name,i,w,u)
                    val+=six[name,i,w,u]
                for z in types(q,i,s):
                    refund=sum(G[i]-G[u0-1] for u0 in rest)
                    assert val+refund>=need(z,i)+credit(i,min(s,p+1)),('stop',z,i,w,u)
                    stops+=1
                    state=z,tuple(rest)
                    new[state]=min(new.get(state,val),val)
                    edges+=1
    states=new
print('Prefix checks passed.',edges,'transitions,',stops,'stops,',exits,'exits.')

from account import debit
assert D>=16 and N>=50
for j in range(3,14):
    assert g[j]>=g[N] and G[13]+G[14]>=G[j-1]+G[28-j]
for s in range(K+1,29):
    for i in range(1,s):
        assert debit(i,s)>=0 and (i==1 or debit(i,s)>=debit(i-1,s))
        for v in range(1,s-i+1):
            assert debit(i,s)+debit(v,s)>=G[i-1]+G[v-1]
print('Change-index meeting inequalities and the transition at support 29 passed.')
count=0
for s in range(K+1,2*N+3):
    for i in range(1,min(N+1,s)):
        q=2*debit(i,s)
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
    for q,z in [('P',460),('C',279),('O',560)]:
        assert pays(2*h[i],H[i]+role(q,i)+z*m),(q,i)
    assert role('C',i)>=-190*m
assert h[1]-h[2]>=190*m and 2*h[1]+h[2]-h[3]>=739*m
assert 2*h[1]+h[2]>=560*m+2730*10**11 and 4*h[1]-W0>=2*h[1]+2730*10**11
assert h[1]-h[4]>=2730*10**11 and h[5]<=45*m and h[6]<=35*m
assert 1-hi(-3*c)>(1-lo(-2*c))*hi(Q(680*m-h[1],unit))
# One or two stopping children.
stop=3*h[1]-h[2]-15746*10**10+role('P',2)
assert pays(2*h[1]+h[2],stop)
# Mixed child pair. When the sibling output is exceptional we use
# the Jensen saving J on these two parents. Otherwise just V is needed.
assert H[4]-190*m>=H[3] and role('C',3)>=0
assert pays(h[1]+Q(h[2],2),Q(stop+min(H[4]+role("C",4),H[5]-190*m)+h[1]+h[2]-460*m-2*V,2))
for t in (2,3):
    for y in range(3,33):
        x=Q(2*h[1]+h[2]+h[t]+(h[y]+h[y-1] if y<32 else 0),2)
        amount=stop+H[t]+h[1]+h[2]+role('C',t)+credit(t,y)
        amount-=max(V,2*V-(47 if y==3 else 97)*m)
        if y<32:
            z=amount+H[y]+role('P',y)
            assert (lower(x)-grid)**2*(ex[y]-grid)*lower(z)>lower(x)**2*ex[y]*grid,('mix',t,y)
        else:assert pays(x,Q(amount-460*m,2)),('mix',t,y)

j=N+1
assert N==414 and C==1430*m
assert (1+rho)*C>=2022*m and 512>415*hi(Q('.205'))
assert Q(C,unit)*(j+2)/(j-1)<=Q('1.45')
assert (1-Q(1,j))/18>Q('2.112')/49 and j>=7**3
assert (1-Q(1,j))*Q(17,18)>=Q('.93')
assert 27*Q('.93')*Q(C,2*unit)**2>Q('2.33')**3
assert Q('2.33')-Q('1.45')/7>=Q('2.112')
assert 22*205+33000>37500 and 33*64==2112
assert pays(2*h[j],H[j]+h[2]+role('O',j)+Q(75*m,2))
assert pays(2*h[j],2*H[j]+h[2]-h[j]+role('C',j)+role('P',j),j)
print('Degree and infinite continuation checks passed.')
from grants import check_grants,grant
check_grants(h)
pairs=0
for t in range(2,N+1):
    for y in range(t+1,M+1):
        x=h[t] if y==M else h[t]+h[y-1]
        z=H[t]+2*h[1]+h[2]+credit(t,y)
        if y<M:assert pays(x,z+role('O',t)),('singleton',t,y)
        z=H[t]+2*h[1]+h[2]+paired(t,y)+grant(t,y)
        assert pays(x,z+role('C',t)+H[y]+role('P',y)-h[y],y),('parent',t,y)
        pairs+=1
    for r0 in range(4,13):
        y=r0*N
        k=y+N-1
        x=h[t]+(Q(C,k*(k-1)) if r0<12 else 0)
        z=H[t]+2*h[1]+h[2]+credit(t,y)+role('O',t)
        assert pays(x,z),('interval',t,y)
print('Parent checks:',pairs,'singleton checks:',pairs+8*(N-1))
print('Tail balance and interval checks passed.')
W=list(accumulate(h[:N+1]))
for d,n,J in ((1,2,2),(2,4,7),(3,4,10),(7,8,268),(15,16,195472)):
    assert lower(n*W[d])>=grid*J
S=Q(W[N],unit)+Q(C,N*unit)
assert lower(S*unit)>grid*Q('2.2801') and base*lo(-S)>1 and base<Q('2.5')
print('Six necessary conditions passed.')
print('N =',N,'K =',K,'D =',D,'W(infinity) =',S)
print('exp(W(infinity)) <',base,'by rational comparison.')
p=Q(W[15],unit)
j16=int(lo(p)**16)
assert lo(-p)>0 and (j16+1)*lo(-p)**16>1 and lo(p)**16>j16
print('M(16) <=',j16,'using 10^15 W(15) =',W[15])
# Elementary steps quoted in Section 13 of the paper.
Hstar=min(H[4]+role('C',4),H[5]-190*m)
assert all(H[t]+role('C',t)>=Hstar for t in range(4,M+1))  # H_t + C_t >= H_* for 4 <= t <= 4N
assert Q('1.25')*Q('.58')>Q('.72') and 4*Q('.180')==Q('.72')
assert lower(2*h[1])>2*grid  # e^{2h_1} > 2, that is 2h_1 >= log 2
print('All checks passed.')
