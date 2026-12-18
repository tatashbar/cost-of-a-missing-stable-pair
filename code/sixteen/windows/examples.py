"""Evaluate every row on four explicit histories, independent of the dual multipliers."""
from check import up, objective
from collections import Counter
assert __debug__

def benchmark(m):
    pairs=[(i,i^t^(t-1)) for t in range(1,16) for i in range(16) if i<(i^t^(t-1))][:m]
    lines=[[] for _ in range(16)]
    at=list(range(16))
    visited=[{i}for i in at]
    past=[]
    for k,(i,j) in enumerate(pairs):
        at[i],at[j]=at[j],at[i]
        history=1<<k
        for u in i,j:
            assert at[u] not in visited[u]
            visited[u].add(at[u])
            if lines[u]:history|=past[lines[u][-1]]
            lines[u].append(k)
        past.append(history)
    all_events=(1<<m)-1
    free=[all_events ^ (past[i]|sum(1<<j for j in range(i+1,m) if past[j]>>i&1))
          for i in range(m)]
    windows=[[] for _ in range(15)]
    masks=[]
    for order in lines:
        masks.append(sum(1<<i for i in order))
        for start in range(len(order)):
            link,span=all_events,0
            for b,i in enumerate(order[start:]):
                link &= free[i]
                span |= 1<<i
                windows[b].append((span,link))
    return windows,masks

def data(m):
    windows,masks=benchmark(m)
    values=Counter({():1})
    for b,group in enumerate(windows):
        n=14-b
        values[b,]=len(group)
        for span,link in group:
            z=link.bit_count()
            if b<7:
                values['u',b,z]+=1
                for mask in masks:
                    values['h',b,z,(link&mask).bit_count()]+=1
                values['h',b,z,0]-=16-n
            for r in range(max(0,n-1)):
                if r<b and b>=7:continue
                for other,linked in windows[r]:
                    if (other&link)!=other:continue
                    common=linked&link
                    if b<7 and r<n-3 and r<z:
                        values['w',b,z,r]+=common.bit_count()
                    if r<b:continue
                    values[b,r]+=1
                    if b+2*r+6>16:continue
                    for mask in masks:
                        count=(mask&common).bit_count()
                        for j in range(r,count):
                            values[b,r,j]+=count-j
    assert min(values.values())>=0
    return values

if __name__=='__main__':
    for m in range(117,121):
        values=data(m)
        def evaluate(row):
            return sum(coeff*values[k] for k,coeff in row.items())
        rows=up(m)
        for key,form in rows.items():
            slack=evaluate(form)
            assert (slack==0 if key[0]=='eq' else slack>=0),(key,slack)
        triples=evaluate(objective())
        if m==120:assert triples==17592
        print('benchmark prefix',m,'rows',len(rows),'triples',triples,flush=True)
