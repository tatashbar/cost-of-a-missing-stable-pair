"""Rational checks for the three-event branch with a fourth label."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from linkcheck import Q,lo,hi

def check_chain():
    v=Q('.095')
    h=Q('.34658')
    assert 2*v==Q('.190') and h+2*v<Q('.54') and 8*v<Q('1.08')
    assert Q('.34657')-Q('.13994')>=Q('.206')
    assert h+Q('.08918')+2*Q('.13994')<Q('.716')
    assert h<=Q('2.48')*Q('.139904') and Q('.139904')>2*Q('.069')
    assert (h+Q('.13994'))/2<Q('.244') and Q('.13994')<Q('.14')
    for y,p in [(2*h,Q('.106')),(Q('.244')+Q('2.48')*Q('.106'),Q('.069')),
                (Q('.14')+Q('1.8')*Q('.069'),Q('.031'))]:
        assert (hi(v)-1)*(hi(y)-1)<1-hi(-p)
    assert Q('7.4')*(hi(Q('.126'))-1)<1
    assert Q('.34657')-Q('.031')>v+Q('.220')
    assert 1+Q('7.4')*(1-hi(Q('-.220')))>hi(h+Q('.54'))
    for k in [1,2]:
        a=-Q('.716')-k*v
        d=k*(Q('.206')-v)
        assert 4*lo(a)*(1-hi(a-d))>1
    print('Ordinary fourth-label branch checks passed.')

if __name__=='__main__':
    check_chain()
