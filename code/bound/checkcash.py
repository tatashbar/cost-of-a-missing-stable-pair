"""Signed surplus for one and two shared swaps."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from linkcheck import Q,lo,hi
a,b,c,d,e,f,g = map(Q,['.34657','.34658','.139904','.13994','.08912','.08918','.055'])
V=Q('.190')
assert a-d+(c-f)/2>=Q('.23199')
P=hi(b+f)
assert 1<P<2 and 2*f<Q('.179')
# One pair sharing a swap
assert max(d-Q('1.48')*e,f-Q('1.48')*g,Q('.0585')-Q('1.48')*Q('.040'),
           Q('.042')*(1-Q('1.48')/Q('1.8')))<=Q('.00806')
assert d+Q('.00806')<=Q('.148')
p=Q('.1378')
assert Q('.148')+Q('.74')*p<Q('.25')
F=hi(b+V/2)
assert Q('.5')+Q('1.24')*lo(-Q('.148')-Q('1.24')*Q('.179'))>Q('.74')*F
assert lo(p/2)-hi(-Q('.148')-Q('1.24')*p)>F*(1-lo(-Q('.148')-Q('.74')*p))
R=lo(-Q('.25'))
A=lo(-V/2)
t=hi(-Q('.23199'))
assert A*A>t and P<(2+R)*A and 1-A<R*(A-t)
# Two pairs sharing swaps
U=3*hi(-2*a-c+f)
assert (P-3*lo(-2*a-c+f))*hi(V)<1 and U*hi(V)<1+lo(-2*d)
print('Shared-swap comparisons passed.')
