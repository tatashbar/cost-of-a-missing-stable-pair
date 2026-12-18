"""Additional payment in thousandths for the five-label sum."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')


def common_future(keys):
    """keys is a list of (type, index, waiting tuple, arrival) with multiplicity."""
    if sum(q == 'A' for q, i, w, u in keys) != 4:
        return 0
    if sum(q == 'C' and i == 2 for q, i, w, u in keys) != 2:
        return 0
    if any((q == 'C' and u == 1) or (q == 'S' and i == 4) for q, i, w, u in keys):
        return 0
    j=sum(q=='C' and i==3 for q,i,w,u in keys)
    return (300,360,428)[j]

# Extra allowance for the starred row in thousandths.
increments=(((0,22,44),(8,31,53),(15,38,61)),
            ((3,25,47),(13,35,58),(22,44,67)),
            ((5,27,49),(16,38,61),(26,49,72)))
def check_common():
    from linkcheck import lo,hi
    for j,D in enumerate([150,180,214]):
        for n in range(3):
            d=Q(D+12*n,1000)
            a,b=Q('.344')-d,Q(13994-2538*j-1500*n,100000)
            assert (1-lo(-b))*hi(d+Q('.14'))<1-hi(-a)
            assert 0<b and d<=Q('.238')
    assert Q('1.8')*hi(Q('.658'))<Q('3.5') and hi(Q('.658'))<2
    assert Q('.95')*lo(-Q('.399'))>Q('2.5')*hi(-Q('.484'))*(hi(Q('.28'))-1)
    assert 1-Q('.09')/2>Q('.95') and Q('.34657')+Q('.139904')>Q('.484')
    assert Q('.08918')-Q('.0585')>Q('.030') and Q('.13994')-Q('.08918')==Q('.05076')
if __name__=='__main__':check_common()
