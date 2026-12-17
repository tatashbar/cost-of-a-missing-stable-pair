"""Exact certificate. Run with Python 3.10+ alongside weights.txt and linkcheck.py."""
from fractions import Fraction as Q
from itertools import accumulate
from pathlib import Path
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # lets python -I find the modules next to this file
from linkcheck import check, lo, hi

if not __debug__:
    raise RuntimeError("Run without -O so assertions are enabled.")

base = Q("2.5268651")
unit, grid = 10**15, 10**25
lines = Path(__file__).with_name('weights.txt').read_text().splitlines()
V, lam, C = [Q(int(x),unit) for x in lines[1].split()[1:]]
h,g,b,r,k = ([Q(0)] for _ in range(5))
for i,line in enumerate(lines[3:],1):
    row = list(map(int,line.split()))
    assert len(row)==6 and row[0]==i
    for z,x in zip((h,g,b,r),row[1:5]):
        z.append(Q(x,unit))
    k.append(row[-1])
N = len(h)-1
M = 4*N
rho, delta, tau = Q('.414'), Q('.23'), Q('.07')
e2, e3, e4 = Q('.0984'), Q('.120'), Q('.133')
for i in range(N+1,M+1):
    h.append(C/(i*(i-1)))
    g.append(h[i]/2)
    b.append((rho*i-delta)*h[i])
H = list(accumulate((i+1)*h[i]+b[i] for i in range(M+1)))
G = list(accumulate(g))
def R(i,s):
    return r[i]*max(0,s-k[i]) if i<=N else 0

def lower(x):
    # floor Horner for exp(x/32) then square five times, scaled by grid
    assert x>=0
    t = x.numerator*grid//(32*x.denominator)
    y = grid
    for j in range(24,0,-1):
        y = grid + y*t//(grid*j)
    for _ in range(5):
        y = y*y//grid
    return y

def pays(x,z,w=0):
    # L(x) + optional L(2 h_w) <= z
    a = lower(x)
    left, right = (a-grid)*lower(z), a*grid
    if w:
        left *= E[w]-grid
        right *= E[w]
    return left>right

def difference(x,y,v):
    # L(x)-L(y) > v
    return (1-hi(-y)) > (1-lo(-x))*hi(v)

E = list(map(lower,(2*x for x in h)))
check()
assert N>=20 and C>0 and Q('.133')<=lam<=Q('.165') and 0<=V<=Q('.065')
assert Q('.34657')<=h[1]<=Q('.34658') and E[1]>2*grid
assert Q('.145')<=h[2]<=Q('.1463') and h[3]<=Q('.094') and h[4]<=Q('.062')
assert g[1]==g[2]==b[1]==b[2]==b[3]==0 and g[3]>=e4-e3
assert all(0<h[i+1]<=h[i] and 0<=g[i]<=h[i] and b[i]>=0 and r[i]>=0
           and k[i]>=4 and (i<3 or g[i]>=g[i+1]) for i in range(1,N+1))
assert (1-hi(-h[1]-h[2]))**2*lo(-Q('.16'))>(1-lo(-2*h[1]))*(1-lo(-2*h[2]))
assert pays(2*h[1]+h[2],3*h[1]-h[2]-e2)
assert pays(h[1],4*h[1])
assert 4*h[1]>=2*h[1]+V+lam and 2*h[1]>=h[2]+2*lam+V
assert h[1]>=h[2]+lam and h[2]>=V
assert difference(2*h[2],7*h[2]/3,2*lam+h[2]-h[1])
x = Q('.18')
assert (Q('1.825')-3*Q('2.45')*x*x)**2 < 4*Q('4.41')*(Q('.175')-2*Q('2.45')*x**3)
assert (1-h[3]**2)**2 > Q('.98')
print('Small constants, signs and monotonicity through the junction passed.')

pairs = 0
for s in range(5,2*N+3):
    T = G[s-3]
    B = G[s//2-1]+G[(s+1)//2-1]
    D = max(B,T,G[s-2]-V)
    for i in range(1,min(N+1,s)):
        U = (s-max(4,i+1))*(h[i]-g[i])+G[i-1]-b[i]-R(i,s)
        fee = (s-3)*V+lam if i==1 else 2*V if i==2 else 0
        assert U>=D/2+fee,(i,s,'regular')
        if i in (2,3):
            assert U >= (e4 if i==2 else lam-e4)+max(0,T-D/2),(i,s,'initial')
        pairs += 1
assert all(h[i]-g[i]-r[i]-(V if i==1 else 0)>=g[N+1]/2 for i in range(1,N+1))
assert rho*(N+1)>2*delta and G[N]>=2*b[N+1]+C/(2*N) and g[N]>=h[2*N+1]
assert (1+rho)**2<2 and (1+rho)*(1+2*delta)>2
assert 2*N*(N-1)>=((1+rho)*N-Q('.5')-delta)**2
for i in range(N+1,2*N+1):
    for j in range(3,N+1):
        assert (2*j-i-1)*h[i]/2+G[i-1]-G[j-1]>=b[i],(i,j)
print('Support comparisons:',pairs,' Tail balance comparisons:',N*(N-2))

assert (1+rho)*C>=2+tau and (1-delta)*C*N>=2+tau*(N+2) and (1-delta)*C>tau
for d in range(2,N+2):
    assert pays(2*h[d],H[d]+h[2]+(e2 if d==2 else lam)),d
assert pays(2*h[N+1],H[N+1]+h[2]-lam-V)
assert Q(386,7)**7*Q(200,193)**200 > hi(Q('.1759'))**200
assert pays(2*h[N+1],2*H[N+1]+h[1]+h[2]+Q('.1759')-Q('.693148'),N+1)
assert lower(Q('.693148'))>2*grid
print('Degree and infinite tail conditions passed.')

def credit(t,y):
    value = R(t,y)+R(t-1,y-1)+g[t]*max(0,y-t-1)+g[t-1]*max(0,y-t-2)
    if t==2 and y>=5:
        value += V*(1+int(y>=6))
    if t==3 and y>=5:
        value -= e4-e3
    return value

cases = 0
for t in range(2,N+1):
    for a in range(t+1,M+1):
        c = h[t]
        x = c if a==M else c+h[a-1]+Q('1.825')*h[a]
        assert pays(x,H[a]+H[t]+h[1]+h[2]+credit(t,a),a),('parent',a,t)
        for j in (2,3):
            x = c if a==M else c+sum(h[a-j+1:a+1])
            assert pays(x,H[t]+2*h[1]+h[2]+credit(t,a-j+2)-lam-V),('singleton',t,a,j)
        cases += 1
print('Parent comparisons:',cases,' Singleton comparisons:',2*cases)
W = list(accumulate(h[:N+1]))
for d,n,J in ((1,2,2),(2,4,7),(3,4,10),(7,8,268),(15,16,195472)):
    assert lower(n*W[d])>=grid*J
S = W[N]+C/N
assert lower(S)>grid*Q('2.2801') and base*lo(-S)>1 and base<Q('2.575')
print('All six necessary conditions passed.')
print('N =',N,' M =',M,' W(infinity) =',S)
print('Exponential strictly below',base,'(exact rational). All checks passed.')
