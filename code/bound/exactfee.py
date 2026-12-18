"""Exact scalar inequalities for the six-label allowances."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from fractions import Fraction as Q
from math import factorial
def lo(x):
    return sum(x**i/factorial(i) for i in range(22))
def hi(x):
    return 1/lo(-x)
def check():
    h1,h2,h3,h4,h5=map(Q,['.34658','.13994','.08918','.0585','.042'])
    l1,l2,l3=map(Q,['.34657','.139904','.08912'])
    # Initial swap following a double link.
    assert l2-h3>l3-h4
    for d,c,g,L,u,t in [(2,100,30,7,755,755),(4,190,61,5,786,755),(4,320,94,4,833,836)]:
        c,g,u,t=(Q(n,1000) for n in (c,g,u,t))
        h=h5 if c==Q('.32') else h4
        assert lo(-2*h2+(d*(h2-h)/4 if d>=4 else 0))>u
        assert lo(-2*(h3 if c==Q('.32') else h2))>t
        assert d*(l3-h)/2>g>c/4
        target=Q('.285')+c/d
        assert t*(1+u)-L*(hi(c/4)-1)>Q('.75')*hi(target)
        v=1-(1-t)/L
        for q in (Q(0),c/4):
            assert lo(4*q/d)*(1+v+v*v*L*(1-hi(q-g)))>Q('1.5')*hi(target)
    # Isolated single link.
    assert 2*h3+h2+h4<Q('.377')
    assert l1-(h4+h3)/2+(l2-h3)/2>Q('.297')
    assert lo(-Q('.377'))*(1-hi(Q('.122')-Q('.297')))**2>(hi(Q('.122'))-1)**2
    assert 4*Q('.244')>4*Q('.1875')+Q('.220')
    assert Q('.220')>=Q('.080')+2*Q('.067')
    # Two different exceptional labels.
    assert lo(-4*h2)*(1-hi(Q('.07')-Q('.206')))**2>(hi(Q('.07'))-1)**2
    assert l1-h2>Q('.206')
    assert lo(-h2-h4)>Q('.819') and lo(-h3-h4)>Q('.862')
    assert lo(-h2-h3)>Q('.795')
    assert l2-h4>Q('.081')
    assert hi(h1+(h2+h4)/2)-1<Q('.57')
    assert hi(h1+(h3+h4)/2)-1<Q('.525')
    q=Q('.02')
    r=Q('.819')
    assert min(2*Q('.795')-10*(hi(q)-1),1+5*r*(1-hi(q-Q('.081'))))>hi(Q('.20'))
    assert 4*(1-Q('.57'))*Q('.20')>Q('.16')
    for x in (Q(0),q):
        limit=(Q('.380')+Q('.096')+Q('.08')-4*x)/Q('1.9')
        assert min(2*Q('.795')-12*(hi(x)-1),1+6*Q('.862')*(1-hi(x-Q('.081'))))>hi(limit)
    assert lo(-2*h4)>Q('.889') and lo(-2*h3)>Q('.836')
    assert l2+l3-2*h4>Q('.111') and hi(h1+h4)<Q('1.5')
    for x in (Q(0),Q('.035')):
        limit=(Q('.380')+Q('.096')+Q('.14')-4*x)/2
        assert min(2*Q('.836')-10*(hi(x)-1),1+5*Q('.889')*(1-hi(x-Q('.111'))))>hi(limit)
    print('Six-label allowance inequalities passed.')
if __name__=='__main__':check()
