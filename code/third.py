"""Full-support examples and bridge checks for the recursive second value."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # lets python -I find the modules next to this file
from itertools import product
from collections import Counter
from second import count
from profiles import preferences

def altered(n):
    old=list(range(n))
    for r in range(1,n):
        current=[i^(3-r if i<4 and r in (1,2) else r) for i in range(n)]
        assert sorted(current)==list(range(n))
        perm=[old.index(w) for w in current]
        assert all(i!=j and i==perm[j] for i,j in enumerate(perm))
        yield [(i,j) for i,j in enumerate(perm) if i<j]
        old=current

def witness(n):
    return [e for row in altered(n) for e in row]

def base():
    pairing=[(3,12),(5,10),(9,6)]
    def f(i,t):
        if t==0:return 10
        return 2 if any(not(t&b) for b in pairing[i]) else 1
    outcomes={}
    for a,b,c,d in product(range(3),repeat=4):
        pattern=tuple(sorted(Counter((a,b,c,d)).values(),reverse=True))
        v=sum(f(a,t)*f(b,t)*f(c,15^t)*f(d,15^t) for t in range(16))
        assert outcomes.setdefault(pattern,v)==v
    assert outcomes=={(4,):268,(3,1):254,(2,2):250,(2,1,1):248}
    for p,v in outcomes.items():print('multiplicities',p,'ideals',v)

if __name__=='__main__':
    base()
    for n,I,D in ((8,268,20),(16,195472,5360),(32,104310534400,1047729920)):
        rows=list(altered(n))
        preferences(n,witness(n))
        expected=I-7*D//10
        if n<=16:assert count(rows)==expected
        print(n,'counted' if n<=16 else 'by formula',expected)
