"""Compute the 363 pair and triple bounds using only Python integers and fractions."""
import csv
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # lets python -I find the sibling modules
from itertools import combinations
from functools import cache
import cross, paircap
from reserve import overshoot

if not __debug__:
    raise RuntimeError("The verification requires assertions.")

def four_men():
    # Six events exhaust all twelve new partnerships. Every event is a swap.
    choices = list(combinations(range(4),2))
    def visit(mate,seen,latest,d):
        if d==6:
            assert all(p!=63 for p in latest)  # No event has all six events in its past.
            return 1
        words=0
        for i,j in choices:
            x,y=mate[i],mate[j]
            if seen[i]>>y&1 or seen[j]>>x&1:
                continue
            u,v,w=mate.copy(),seen.copy(),latest.copy()
            u[i],u[j]=y,x
            v[i]|=1<<y
            v[j]|=1<<x
            w[i]=w[j]=latest[i]|latest[j]|(1<<d)
            words+=visit(u,v,w,d+1)
        return words
    count=visit(list(range(4)),[1<<i for i in range(4)],[0]*4,0)
    assert count>0
    return count

@cache
def caps(w,m):
    return paircap.bound(w,m),cross.bound(w,m)

def run():
    print("Complete four-man swap words checked",four_men(),file=sys.stderr)
    assert [overshoot(16,w,t) for w,t in [(6,14),(7,13),(8,13)]]==[317,283,288]
    assert overshoot(11,5,10)==120
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['width_cap','rotations','pair_cap','triple_cap'])
    for w,expected in [(6,(3118,29837)),(7,(3128,30069)),(8,(3133,30188))]:
        rows=[caps(w,m) for m in range(121)]
        assert rows[-1]==expected and tuple(map(max,zip(*rows)))==expected
        print("Width",w,"witnesses",len(cross.lines(w)),"maxima",*expected,file=sys.stderr)
        for m,(u,v) in enumerate(rows):
            assert min(u,v)>=0
            out.writerow([w,m,u,v])

if __name__=='__main__':
    run()
