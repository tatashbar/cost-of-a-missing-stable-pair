"""Signed surplus for two exceptional outputs, in both orders."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from linkcheck import Q,lo,hi
assert Q('.34657')-Q('.13994')>=Q('.20663')
bound=hi(Q('.34658')+Q('.08918'))
rate=lo(-2*Q('.13994'))
assert 1<bound<2 and 0<rate<1
for k in (1,2):
    a=lo(-Q('.157499')*k/2)
    t=hi(-Q('.20663')*k)
    assert a*a>t
    assert bound<(2+rate)*a
    assert 1-a<rate*(a-t)
