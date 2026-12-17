import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from linkcheck import Q,lo,hi
assert Q('.34658')+3*Q('.13994')<Q('.767')
assert Q('.13994')*4==Q('.55976')
assert Q('.34657')-Q('.13994')>=Q('.206')
assert 2*Q('.14')>Q('.10')
assert Q('.38') + Q('.10') < min(Q(11,4)*Q('.165')+Q('.047'),Q(11,4)*Q('.175'))
assert Q('.34657')-Q('.08918')>=Q('.257')
for p,c,d,z in [('.55976','.206','.206','.165'),('.767','.206','.206','.14'),('.55976','.206','.257','.175')]:
    r,C,D=lo(-Q(p)),hi(-Q(c)),hi(-Q(d))
    t,u=lo(Q(z)),hi(Q(z))
    assert 0<r<1 and u*max(C,D)<1
    assert 4*(1-r*C)*(1-r*D)*t>((1-r)+(1-r*C*D)*u)**2
