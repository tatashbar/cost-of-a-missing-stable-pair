"""Evaluate all rows on four histories with independent choices of sex per coordinate."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from model import model,objective,F
from examples import benchmark
from collections import Counter
assert __debug__

def coordinates(m):
    windows,masks=benchmark(m)
    free={span.bit_length()-1:link for span,link in windows[0]}
    at=list(range(16))
    lines=[[] for _ in at]
    pairs=[(i,i^t^(t-1)) for t in range(1,16) for i in range(16) if i<(i^t^(t-1))][:m]
    for e,(i,j) in enumerate(pairs):
        at[i],at[j]=at[j],at[i]
        for u in (i,j):lines[at[u]].append(e)
    for order in lines:
        masks.append(sum(1<<i for i in order))
        for start in range(len(order)):
            link,span=(1<<m)-1,0
            for b,i in enumerate(order[start:]):
                link &= free[i]
                span |= 1<<i
                windows[b].append((span,link))
    return windows,masks

def data(m):
    windows,masks=coordinates(m)
    c=Counter()
    for b,group in enumerate(windows):
        n=14-b
        c[b,]=len(group)
        if b<6:
            parent=dict(group)
            for span,link in windows[b+1]:
                for bit in (span&-span,1<<(span.bit_length()-1)):
                    z=parent[span^bit].bit_count()
                    c['flow',b,z,link.bit_count()]+=1
                    c['ep',b,z]-=1
        for span,link in group:
            z=link.bit_count()
            if b<7:
                c['u',b,z]+=1
                if b<6:c['ep',b,z]+=2
                for mask in masks:c['h',b,z,(link&mask).bit_count()]+=1
                c['h',b,z,0]-=2*(16-n)
            for r in range(max(0,n-1)):
                if r<b and b>=7:continue
                for other,linked in windows[r]:
                    if (other&link)!=other:continue
                    common=linked&link
                    if b<7 and r<n-3 and r<z:
                        c['w',b,z,r]+=common.bit_count()
                    if r<b:continue
                    c[b,r]+=1
                    if b+2*r+6>16:continue
                    for mask in masks:
                        count=(mask&common).bit_count()
                        for j in range(r,count):
                            c[b,r,j]+=count-j
    assert min(c.values())>=0
    vals=Counter({():1})
    for k,v in c.items():
        power=(len(k) if type(k[0])==int else 2 if k[0] in ('h','w') else 1)
        vals[k]=F(v,2**power)
    return vals

if __name__=='__main__':
    for m in range(117,121):
        vals=data(m)
        def evaluate(row):return sum(coef*vals[k]for k,coef in row.items())
        rows=model(m)
        for key,form in rows.items():
            slack=evaluate(form)
            assert (slack==0 if key[0]=='eq' else slack>=0),(key,slack)
        triples=evaluate(objective())
        if m==120:assert triples==17592
        print('benchmark prefix',m,'rows',len(rows),'triples',triples,flush=True)
