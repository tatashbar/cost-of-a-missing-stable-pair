"""Exhaustive verification of the two small-population caps in Section 4."""
from itertools import permutations

def check(n):
    cycles = [(p,p[1:]+p[:1]) for k in range(2,n+1)
              for p in permutations(range(n),k) if p[0]==min(p)]
    visits=0
    longest=0
    def visit(mate,seen,latest,depth,is_chain):
        nonlocal visits,longest
        visits+=1
        longest=max(longest,depth)
        if n==3:
            assert depth<=2
        if n==4 and depth==6:
            assert not is_chain
        for men,sources in cycles:
            if any(seen[i] & (1<<mate[j]) for i,j in zip(men,sources)):
                continue
            next_mate=mate.copy()
            next_seen=seen.copy()
            next_latest=latest.copy()
            past=0
            for i,j in zip(men,sources):
                past |= latest[i]
                next_mate[i]=mate[j]
                next_seen[i] |= 1<<mate[j]
            for i in men:
                next_latest[i]=past | (1<<depth)
            visit(next_mate,next_seen,next_latest,depth+1,
                  is_chain and past==(1<<depth)-1)
    visit(list(range(n)),[1<<i for i in range(n)],[0]*n,0,True)
    assert longest=={3:2,4:6}[n]
    return visits

if __name__=="__main__":
    assert __debug__
    print("Small chain tests",check(3),check(4))
