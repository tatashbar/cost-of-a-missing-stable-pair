"""Exhaustive checks by direct preference lists and independent prescribed walks."""
from itertools import permutations,product
from collections import defaultdict
from fractions import Fraction
from math import factorial, prod


def arrow_test(pointers):
    for i in range(len(pointers)):
        for _ in range(len(pointers)):
            if pointers[i] is None:
                break
            i=pointers[i]
        else:
            return False
    return True


def prescribed(men, rows):
    n=len(men)
    p0=tuple(row[0] for row in rows)
    if len(set(p0))<n:
        return
    arcs=[[p0[i] for i in range(n)
           if men[i].index(j)<men[i].index(p0[i])] for j in range(n)]
    choices=[a or [None] for a in arcs]
    f=sum(arrow_test(u) for u in product(*choices))
    if not f:
        return
    pos=[0]*n
    arrm=[[0] for i in range(n)]
    arrw=[[0] for j in range(n)]
    down=[1]
    events=[]
    goals=[len(row)-1 for row in rows]
    current=list(p0)
    while pos!=goals:
        for start in range(n):
            walk=[]
            i=start
            while pos[i]<goals[i] and i not in walk:
                walk.append(i)
                i=current.index(rows[i][pos[i]+1])
            if i in walk:
                cyc=walk[walk.index(i):]
                assert len(cyc)>=2
                break
        else:
            return
        e=len(down)
        pred=1<<e
        for i in cyc:
            pred|=down[arrm[i][-1]]
            arrm[i].append(e)
            pos[i]+=1
            current[i]=rows[i][pos[i]]
            arrw[current[i]].append(e)
        assert len(set(current))==n
        events.append(cyc)
        down.append(pred)
    largest=set()
    for v in range(1,1<<len(down),2):
        if any((v>>e)&1 and a & ~v for e,a in enumerate(down)):
            continue
        p=tuple(row[sum((v>>e)&1 for e in a)-1] for row,a in zip(rows,arrm))
        assert len(set(p))==n
        largest.add(p)
    bounds=[{} for j in range(n)]
    for j in range(n):
        s=len(arrw[j])
        for i in range(n):
            if j in rows[i]:
                continue
            k=sum(men[i].index(u)<men[i].index(j) for u in rows[i])
            if k==len(rows[i]):
                b=0
            elif k==0:
                b=s
            else:
                e=arrm[i][k]
                b=s-max(t for t,x in enumerate(arrw[j]) if x!=e and ((down[e]>>x)&1))
            bounds[j][i]=b
    available=[[(i,j) for i,b in tab.items() if b==0] for j,tab in enumerate(bounds)]
    total=0
    for decisions in product(*(range(1<<len(a)) for a in available)):
        above=[{i for k,(i,j) in enumerate(a) if (d>>k)&1}
               for d,a in zip(decisions,available)]
        pointers=[next((current.index(j) for j in row if i in above[j]),None)
                  for i,row in enumerate(men)]
        if not arrow_test(pointers):
            continue
        term=1
        for j in range(n):
            bds=sorted((max(1,b) for i,b in bounds[j].items() if i not in above[j]),reverse=True)
            term*=factorial(len(above[j]))
            term*=prod(len(arrw[j])+k-b for k,b in enumerate(bds,1))
        total+=term
    return frozenset(largest),Fraction(f*total,prod(map(len,choices)))


def test(n,mlists):
    orders=list(permutations(range(n)))
    # Each bit of a word represents one perfect matching.
    incidence=[[sum(1<<k for k,p in enumerate(orders) if p[i]==j)
                for j in range(n)] for i in range(n)]
    want=[{row:[sum(incidence[i][j] for i in row[row.index(x)+1:])
                for x in range(n)] for row in orders} for j in range(n)]
    tests=0
    feasible=0
    maximizers=0
    profiles=0
    for men in mlists:
        possible={}
        options=[[tuple(row[k] for k in range(n) if (mask>>k)&1)
                  for mask in range(1,1<<n)] for row in men]
        for rows in product(*options):
            tests+=1
            res=prescribed(men,rows)
            if res is None:
                continue
            feasible+=1
            fam,num=res
            assert num.denominator==1
            support=sum(1<<(n*i+j) for i,row in enumerate(rows) for j in row)
            possible[support]=(sum(1<<orders.index(p) for p in fam),num.numerator)
        masks=[0]*(1<<len(orders)) if n<=3 else {}
        seen=defaultdict(int)
        mwant=[[sum(incidence[i][x] for x in row[row.index(j)+1:])
                for j in range(n)] for i,row in enumerate(men)]
        fails=[[0 for row in orders] for j in range(n)]
        for j in range(n):
            for k,row in enumerate(orders):
                for i in range(n):
                    fails[j][k]|=mwant[i][j] & want[j][row][i]
        allmask=(1<<len(orders))-1
        for bad in product(*fails):
            profiles+=1
            good=allmask
            for b in bad:
                good&=~b
            assert good
            if not (masks[good] if n<=3 else masks.get(good)):
                masks[good]=sum(1<<(n*i+j) for i in range(n) for j in range(n)
                                if good&incidence[i][j])
            support=masks[good]
            best,num=possible[support]
            assert not good&~best
            if good==best:
                seen[support]+=1
                maximizers+=1
        for s,(best,num) in possible.items():
            assert seen[s]==num,(men,s,best,num,seen[s])
    print('n',n,'profiles',profiles,'support tests',tests,'feasible',feasible,'attaining',maximizers)


if __name__=='__main__':
    test(3,product(permutations(range(3)),repeat=3))
    test(4,[tuple(tuple(i^j for j in range(4)) for i in range(4))])

