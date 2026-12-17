"""Every no-return history on at most four men, every partition into two chains."""
from itertools import permutations, product
cycles = [c for k in range(2,5) for c in permutations(range(4),k) if c[0]==min(c)]
words = colorings = hmax = dmax = fmax = 0
def visit(mate,seen,past,prec):
    global words,colorings,hmax,dmax,fmax
    words += 1
    n=len(prec)
    for colors in product(range(2),repeat=n):
        if any(colors[i]==colors[j] and i not in prec[j] for j in range(n) for i in range(j)):continue
        colorings+=1
        sizes=[colors.count(k) for k in range(2)]
        hmax=max(hmax,*sizes)
        d=sum(max(z-2,0) for z in sizes)
        parity=[colors[:i].count(c)%2 for i,c in enumerate(colors)]
        pairs={ (parity[i],parity[j])[::1 if colors[i]==0 else -1]
                for j in range(n) for i in range(j) if i not in prec[j] }
        dmax=max(dmax,d)
        fmax=max(fmax,d+len(pairs)+sum(min(2,z) for z in sizes))
    for c in cycles:
        if any(mate[c[j-1]] in seen[v] for j,v in enumerate(c)):continue
        p=set().union(*(past[v] for v in c))
        m,s,t=mate[:],seen[:],past[:]
        for j,v in enumerate(c):
            m[v]=mate[c[j-1]]
            s[v]=seen[v]|{m[v]}
            t[v]=p|{n}
        visit(m,s,t,prec+[p])
visit(list(range(4)),[{v} for v in range(4)],[set()]*4,[])
print(words,colorings,hmax,dmax,fmax)
assert hmax<=5 and dmax<=3 and fmax<=8
