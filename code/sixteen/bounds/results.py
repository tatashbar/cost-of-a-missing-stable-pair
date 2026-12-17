"""Check all width and rotation counts. The charge coefficients are verified separately."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # lets python -I find the sibling modules
from pathlib import Path
import csv
import cross, paircap
from small import check

def run():
    print('Small-history checks on three and four men',check(3),check(4))
    root=Path(__file__).resolve().parent.parent
    table=[['width_cap','rotations','pair_cap','triple_cap','ideal_cap','cap_when_v6_zero','necessary_v6_if_target']]
    for w in (6,7,8):
        path=root/'prices'/f'w{w}.txt'
        n,width,dim,A,B=map(int,path.read_text().splitlines()[0].split())
        assert (n,width,dim)==(16,w,3) and A>0 and B==10000000
        path=root/'prices'/f'reduced{w}.txt'
        n,width,dim,C,D,L=map(int,path.read_text().splitlines()[0].split())
        assert (n,width,dim)==(16,w,3) and C>0 and D==B and L>0
        scores=[]
        for m in range(121):
            U=paircap.bound(w,m)
            V=cross.bound(w,m)
            assert U>=0 and V>=0
            cap=1+m+U+V+V*A//B
            base=1+m+U+V+V*C//D
            need=max(0,-(((1+m+U+V-195472)*D+V*C)//L))
            scores.append((cap,m,U,V,base,need))
            table.append([w,m,U,V,cap,base,need if cap>=195472 else 'excluded'])
        print('width, witnesses, A, B, C, L',w,len(cross.lines(w)),A,B,C,L)
        print('pair and triple maxima',max(x[2]for x in scores),max(x[3]for x in scores))
        j=next(i for i,x in enumerate(scores) if x[0]>=195472)
        print('maximum (cap, rotations, pairs, triples, no sixes, required sixes)',max(scores))
        print('first unexcluded',scores[j],'maximum below',max(scores[:j]))
        print('base maximum',max(x[4]for x in scores),'minimum sixes',min(x[5]for x in scores if x[0]>=195472))
        print('necessary sixes',[(m,scores[m][5])for m in range(60,121,10) if scores[m][0]>=195472])
    with open('rotation_bounds.csv','w',newline='') as f:
        csv.writer(f).writerows(table)
if __name__=='__main__':
    run()
