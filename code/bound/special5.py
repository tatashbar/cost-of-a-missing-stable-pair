import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from histories import History,check_groups,check_links,test_links,test_transfers,stats
from checkdeep import stabilize,inverted,cycles
from itertools import permutations
from collections import Counter

def enumerate_all():
    n=5
    labels=range(n)
    def visit(p,seen,pattern,group,current):
        stats['canonical prefixes']+=1
        H=History(n,pattern,range(n,n+n))
        R=History(n,tuple(c[::-1] for c in reversed(pattern)),[x[-1] for x in H.partner[:n]])
        for A,B in ((H,R),(R,H)):
            check_groups(A,B)
            check_links(A)
        test_links(H,R)
        test_transfers(H)
        allowed=[[x for x in labels if p[x] not in seen[i]] for i in labels]
        for h in range(n-1):
            for cycle in cycles(allowed,(h,)):
                subset=stabilize(group,cycle) if len(group)>1 else group
                if not subset:
                    continue
                order=(len(cycle),cycle)
                mask=sum(1<<x for x in cycle)
                if inverted(current,mask,order):
                    continue
                q=p.copy(); vis=seen.copy()
                for x,y in zip(cycle,cycle[1:]+cycle[:1]):
                    q[x]=p[y];vis[x]=seen[x]|{p[y]}
                visit(q,vis,pattern+(cycle,),subset,current+[(mask,order)])
    visit(list(labels),[{x} for x in labels],(),tuple(permutations(labels)),[])
if __name__=='__main__':
    enumerate_all()
    assert stats["canonical prefixes"]==39150
    for k,v in sorted(stats.items()):
        print(k,v)
