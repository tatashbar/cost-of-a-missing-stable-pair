"""Check the strict preferences, distinctness and stability for all ideals."""
from pathlib import Path
from collections import Counter
from functools import reduce
from operator import or_

def check(m,reference):
    R=range(16)
    swaps=[tuple(int(c,16) for c in s) for s in Path(f'full{m}.word').read_text().split()]
    assert len(swaps)==m
    women=list(R)
    men_prefs=[[x] for x in R]
    women_prefs=[[x] for x in R]
    latest=[0]*16
    down=[]
    for k,(a,b) in enumerate(swaps):
        assert a!=b
        women[a],women[b]=women[b],women[a]
        for i in (a,b):
            j=women[i]
            assert j not in men_prefs[i] and i not in women_prefs[j]
            men_prefs[i].append(j)
            women_prefs[j].insert(0,i)
        latest[a]=latest[b]=(1<<k)|latest[a]|latest[b]
        down.append(latest[a])
    lines=['side,person,'+','.join('rank_'+str(i+1) for i in R)]
    for name,side in [('man',men_prefs),('woman',women_prefs)]:
        for i,p in enumerate(side):
            p.extend(sorted(set(R)-set(p)))
            lines.append(','.join(map(str,[name,i]+p)))
    prefs='\n'.join(lines)+'\n'
    file=Path(f'preferences{m}.csv')
    if not file.exists():file.write_text(prefs)
    assert file.read_text()==prefs
    rank=[[p.index(i) for i in R]for p in women_prefs]
    vectors=Counter()
    all_matches=set()
    faces=set()
    cuts=[]
    event_lines=[sum(1<<i for i,e in enumerate(swaps)if a in e)for a in R]
    def visit(candidates,antichain,ideal):
        vectors[antichain.bit_count()]+=1
        if antichain.bit_count()==6:
            cuts.append(ideal)
            t=antichain
            while t:
                faces.add(t)
                t=(t-1)&antichain
        a=bytes(men_prefs[i][(ideal&event_lines[i]).bit_count()]for i in R)
        assert a not in all_matches and len(set(a))==16
        all_matches.add(a)
        partner=[None]*16
        for i,j in enumerate(a):partner[j]=i
        for i,w in enumerate(a):
            for j in men_prefs[i]:
                if w==j:break
                assert rank[j][partner[j]]<rank[j][i]
        while candidates:
            k=candidates.bit_length()-1
            candidates^=1<<k
            visit(candidates&~down[k],antichain|1<<k,ideal|down[k])
    visit((1<<m)-1,0,0)
    assert [vectors[i]for i in range(7)]==reference and max(vectors)==6
    assert sum(reference)==len(all_matches)
    base=reduce(int.__and__,cuts)
    groups=Counter()
    for i in range(m):
        if (1<<i) not in faces or base>>i&1:continue
        groups[tuple(k for k,I in enumerate(cuts) if I>>i&1)]+=1
    e=[1]+[sum(t.bit_count()==k for t in faces) for k in range(1,7)]
    assert e[1]==6+sum(groups.values())
    print(m,'antichains',reference,'stable',len(all_matches))
    print('extendible',e,'gates by arity',dict(sorted(Counter(groups.values()).items())))
if __name__=='__main__':
    assert __debug__
    check(118,[1,118,2383,14148,31475,23470,5525])
    check(120,[1,120,2171,12164,26175,19406,4587])
