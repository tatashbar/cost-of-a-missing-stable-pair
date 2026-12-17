"""Check the transfer table's coverage and compute upper bounds by length."""
from pathlib import Path
from sys import argv
rows={p:{} for p in range(5,9)}
for line in Path(argv[1] if len(argv)>1 else 'flexend.txt').read_text().splitlines():
    if line[:1] not in list('5678'):
        continue
    p,t,states,keys,arcs,used,high,bad,*scores=map(int,line.split())
    assert bad==0 and t not in rows[p]
    start=max(0,2*t-2*p*(p-1)) if p<8 else max(int(argv[2]) if len(argv)>2 else 2,2*t-111)
    assert high==max(scores[min(start,len(scores)-1):])
    rows[p][t]=scores
    if p<8:
        assert max(scores)<=150000
for p,data in rows.items():
    last=(4*p*(p-1)+3)//3
    assert set(data)==set(range(last+1)), (p,max(data),last)
    print('width',p,'lengths',len(data),'maximum across all columns',max(map(max,data.values())))
for n in (2,3):
    for full in (False,True):
        vals={}
        for t,scores in rows[8].items():
            low=max(n,2*t-(112 if full else 111))
            if low>(t+3)//2:
                continue
            vals[t]=max(scores[min(low,len(scores)-1):])
        print('k at least',n,'missing required',not full,'value, length',max((a,b) for b,a in vals.items()))
        for a,b in ((0,53),(54,54),(55,55),(56,56),(57,57),(58,58),(59,75)):
            print(' ',a,b,max(vals.get(t,0) for t in range(a,b+1)))

# Sharper rows when k is fixed or when k is at least four.
for k in (2, 3, 4):
    for limit in (112, 111):
        mx = 0
        for t, scores in rows[8].items():
            if k == 4:
                start = min(15, max(k, 2*t - limit))
                mx = max(mx, *scores[start:])
            elif 2*t-k <= limit:
                mx = max(mx, scores[k])
        expected = {2: (193212,187452), 3: (187849,187849), 4: (183089,177533)}
        assert mx == expected[k][112-limit]
        print('table', 'k = ' if k < 4 else 'k >= ', k, 'budget', limit, 'maximum', mx)
