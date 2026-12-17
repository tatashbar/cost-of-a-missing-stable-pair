"""Exact checks for the full-support second count in the complete-reach class."""
def layers(n, modified):
    prev = list(range(n))
    seen = [{i} for i in prev]
    for r in range(1,n):
        nxt = [i ^ (3-r if modified and i<8 and r in (1,2) else r)
               for i in range(n)]
        assert sorted(nxt)==list(range(n))
        perm = [prev.index(w) for w in nxt]
        assert all(i!=v and perm[v]==i for i,v in enumerate(perm))
        for i,j in enumerate(nxt):
            assert j not in seen[i]
            seen[i].add(j)
        yield [(i,v) for i,v in enumerate(perm) if i<v]
        prev = nxt

def check_reach(n, rows):
    for last in range(len(rows)):
        for man in range(n):
            reached = {man}
            for first in range(last, -1, -1):
                for x,y in rows[first]:
                    if x in reached or y in reached:
                        reached.update((x,y))
                # Every reached vertex belongs to the man's component.
                # Check that this set has no edge to an unreached vertex.
                assert all((x in reached)==(y in reached)
                           for row in rows[first:last+1] for x,y in row)
                assert len(reached) & (len(reached)-1)==0

def count(rows):
    states = {0:1}
    for row in rows:
        for x,y in row:
            pair = (1<<x)|(1<<y)
            nxt = {}
            for banned,v in states.items():
                # An omitted swap prevents later inclusions on its two men.
                nxt[banned|pair] = nxt.get(banned|pair,0)+v
                if not banned & pair:
                    nxt[banned] = nxt.get(banned,0)+v
            states = nxt
    return sum(states.values())

if __name__=='__main__':
    for n,I,D in ((8,268,20),(16,195472,5360)):
        for change in (False,True):
            rows=list(layers(n,change))
            check_reach(n,rows)
            j=count(rows)
            print(n,'modified' if change else 'original',j)
            assert j==I-(9*D//10 if change else 0)
