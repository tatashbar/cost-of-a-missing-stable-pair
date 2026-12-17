"""Rational checks for the three-event branch with a fourth label."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from linkcheck import Q,lo,hi

def check_chain():
    v=Q('.0785')
    h=Q('.34658')
    assert 2*v==Q('.157') and h+2*v<Q('.52') and 8*v<Q('1.04')
    assert Q('.34657')-Q('.13994')>=Q('.206')
    assert h+Q('.08918')+2*Q('.13994')<Q('.716')
    assert h<=Q('2.48')*Q('.139904') and Q('.139904')>2*Q('.065')
    for y,p in [(2*h,Q('.09')),(h+Q('2.48')*Q('.09'),Q('.065')),
                (h+Q('1.8')*Q('.065'),Q('.05'))]:
        assert (hi(v)-1)*(hi(y)-1)<1-hi(-p)
    assert Q('7.2')*(hi(Q('.1285'))-1)<1
    assert Q('.34657')-Q('.05')>v+Q('.218')
    assert 1+Q('7.2')*(1-hi(Q('-.218')))>hi(h+Q('.52'))
    for k in [1,2]:
        a=-Q('.716')-k*v
        d=k*(Q('.206')-v)
        assert 4*lo(a)*(1-hi(a-d))>1
    print('Ordinary fourth-label branch checks passed.')

if __name__=='__main__':
    check_chain()
