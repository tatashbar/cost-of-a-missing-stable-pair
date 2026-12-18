"""Additional parent-child payments. Ratios in hundredths, payments in thousandths."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import isqrt

tiers = [(372,24),(380,20),(385,18),(390,16),(395,14),(400,12),
         (405,11),(410,9),(415,8),(420,7),(430,5),(440,3)]
ratio_rows = {
 (4,7):372,(4,8):430,(5,8):372,(5,9):400,(6,9):372,(6,10):380,
 (6,11):420,(7,11):372,(7,12):390,(7,13):430,(8,12):372,
 (8,13):372,(8,14):390,(8,15):430,(9,14):372,(9,15):380,
 (9,16):400,(9,17):440,(10,16):372,(10,17):380,(10,18):405,
 (10,19):440,(11,18):372,(11,19):395,(11,20):420,(12,20):380,
 (12,21):400,(12,22):430,(13,22):385,(13,23):410,(13,24):430,
}
rows = {key:(x,dict(tiers)[x]) for key,x in ratio_rows.items()}

def grant(t,d):
    return rows.get((t,d),(0,0))[1]*10**12

def root(x):
    return Q(1+isqrt(int(x*10**20)),10**10)

def check_grants(h):
    from linkcheck import lo,hi
    assert 34657*10**10<=h[1]<=34658*10**10
    assert 139904*10**9<=h[2]<=13994*10**10
    assert h[3]<=8918*10**10
    assert 55*10**12<=h[4]<=585*10**11
    assert h[5]>=40*10**12 and h[6]<=32*10**12 and h[7]<=25*10**12
    for (t,d),(r,c) in rows.items():
        assert 7<=d and 4<=t<d and 0<c<=24
        assert 100*(h[t]+h[d-1])<=r*h[d],('ratio',t,d,r)
    a,b=Q('.34657'),Q('.34658')
    assert Q('.95')*(hi(b)-lo(-b))**2<(2*b)**2
    assert Q('.95')*Q(55-25,55+25)**2>Q('.04')+Q('.024')
    assert Q('.95')*Q(40-25,40+25)**2>Q('.005')+Q('.024')
    assert 2*Q('.95')*Q(139-58,139+58)**2>Q('.047')+Q('.048')
    @lru_cache(None)
    def intervals(c):
        return [(root(Q(c*(i+1),950*50)),hi(b+Q(c*(50-i),100000))-1)
                for i in range(50)]
    for r,c in tiers:
        for q,x in intervals(c):
            z=r*x/200
            assert root(1+Q(3,2)*z*z)*q+z*(1+Q('.354')*q*q)<1
    for (r,c),(r1,c1) in combinations_with_replacement(tiers,2):
        for q,x in intervals(c+c1):
            assert (1+Q('.708')*q)*(r+r1+abs(r-r1)*q)*x<400
    # If a payment is still needed, the two continuing lines have
    # similar costs and the shared output enjoys a stronger saving.
    assert root(Q(24,950))<Q('.16') and root(Q(48,950))<Q('.225')
    assert Q('.0905')<Q('.11')*Q('.84') and Q('.025')<Q('.031')*Q('.84')
    assert a-(Q('.11')*Q('1.16'))/2+(Q('.139904')-Q('.031')*Q('1.16'))/2>Q('.32')
    # One and two shared swaps.
    P=hi(b+Q('.08918'))
    U=3*hi(-2*a-Q('.139904')+Q('.08918'))
    for n in (1,2):
        G=lo(-Q('.055')*n-Q('.14')*(2-n))
        A=lo(-Q('.190')-Q('.024')*n)
        C=hi(-Q('.32'))
        D=hi(-Q('.23199')) if n==1 else C
        assert A>max(C,D,P-1)
        assert 4*A*(1-G*G*C)*(1-G*G*D)>(1+A-G*G*(A+C*D))**2
        F=hi(Q('.190')+Q('.012')*n)
        assert (P-3*lo(-2*a-Q('.139904')+Q('.08918')))*F<1 and U*F<1+G
    # Ordinary singleton chains.
    assert 1-hi(-Q('.022'))>(hi(Q('.095'))-1)*(hi(Q('.1958'))-1)
    assert 8*(hi(Q('.117'))-1)<1 and a-Q('.117')>Q('.229')
    assert 1+8*(1-hi(-Q('.229')))>hi(b+Q('.60'))
    assert b+Q('.190')+Q('.024')<Q('.60')
    for k in (1,2):
        e=Q('.111')*k
        T=-Q('.716')-Q('.095')*k
        assert 4*lo(T)*(1-hi(T-e))>hi(Q('.024'))
