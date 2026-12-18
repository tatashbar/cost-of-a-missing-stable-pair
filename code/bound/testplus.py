"""Test extra parent savings on two types of five-label sets in both directions."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from collections import Counter,defaultdict
from itertools import accumulate
from random import Random

from histories import (History,exhaustive,random_history,irving_leather,
                       check_groups,check_links,test_links,transfer_key)
from account import h,unit
from linkcheck import J,extra,demand,up,down,Q

if not __debug__:raise RuntimeError
hits=Counter()
def check(H):
    byset=defaultdict(list)
    for e in H.events:
        if H.s[e]==5:
            T=frozenset(H.S[e])
            for z in H.people[e]:
                byset[T].append((z,transfer_key(H,z,H.idx[z][e])))
    centers=set()
    exclusive=set()
    for T,row in byset.items():
        letters=sorted(key[0] for z,key in row)
        cffp=letters==list("CFFP")
        peer=letters.count('A')==4 and any(key[0]=='C' and key[-1]==1 for z,key in row)
        if not (peer or cffp):continue
        pair={a for a in H.initial if H.S[a]<=T}
        assert len(pair)==2
        C,=[e for e in H.events if H.s[e]==3 and H.S[e]<=T]
        a,=pair & H.past[C]
        b,=pair-{a}
        parents=H.people[a]&H.people[C]
        pset=tuple(z for z in parents if H.d[z]>=3 and H.S[H.line[z][3]]==T)
        assert pset
        for z in pset:
            assert H.line[z][3] in H.future[b]
            assert set(H.line[z][1:])-H.future[b]=={a,C}
        # Calculate exactly the extra cost after the omitted future is removed.
        linked=H.people[a]-parents
        assert len(linked)==len(parents)==2
        assert all(set(H.line[z][1:])-H.future[b]=={a} for z in linked)
        save=sum(h[len(set(H.line[z][1:])-H.future[b])]-h[H.d[z]] for z in H.people[a])
        assert save>=sum(h[1]-h[H.d[z]] for z in linked)+sum(h[2]-h[H.d[z]] for z in pset)
        if cffp:
            e,=[e for e in H.events if H.S[e]==T]
            x,=[z for z,key in row if key[0]=='C']
            r,=pset
            assert H.child[x]==r and H.line[x][2]==e
            assert {z for z,key in row if key[0]=='P'}=={r}
            f=H.singles[a][b]
            assert len(H.singles[a])==1 and f not in H.stopped
            assert H.S[f]<T and len(H.out[f])==2
            assert H.people[f]&H.people[a]==linked
            assert sum(H.line[z][3:4]==[e] for z in linked)==1
            assert sum(H.line[z][3:4]==[e] for z in H.people[b])==1
            assert not any(H.d[z]>=2 and H.S[H.line[z][2]]==T for z in H.people[b])
            assert a not in centers and a not in H.coupon
            centers.add(a)
            if min(H.d[z] for z in parents)==2:
                assert sum(H.d[z]==1 for z in H.people[C]-parents)==1
                assert H.s[H.line[x][2]]==5
                hits['CFFP with a stopped child']+=1
            else:
                deg=lambda o:tuple(sorted(min(6,H.d[z])-2 for z in o))
                i,p=deg(linked),deg(parents)
                assert min(p)>=1
                if max(p)==4:
                    assert J(*p)>= (Q('.04') if min(p)<=2 else Q('.005') if min(p)==3 else 0)
                    hits['CFFP with a long parent']+=1
                else:
                    assert C not in exclusive
                    exclusive.add(C)
                    vals=sorted(i+p)
                    assert J(vals[0],vals[3])+J(vals[1],vals[2])>=0
                    hits['CFFP with shorter continuing parents']+=1
        else:
            assert all(H.S[H.line[z][2]]==T for z in linked)
            active=[f for j,k,o,v,f in H.kept if b in (j,k)]
            assert len(active)<=1
            if active:
                assert all(H.d[z]>=2 for z in H.people[b])
                assert max(H.d[z] for z in H.people[b])>=3
                assert sum(h[H.d[z]] for z in H.people[a]|H.people[b])<=2*509*10**12
                need=231 if min(H.d[z] for z in H.people[a])==2 else 282
                assert save>=2*need*10**12
                hits['active peer']+=1
            else:
                hits['peer without an active link']+=1
    hits['directions']+=1

def one(n,w):
    F=History(n,w,range(n,2*n))
    R=History(n,tuple(a[::-1] for a in reversed(w)),[p[-1] for p in F.partner[:n]])
    for H,K in [(F,R),(R,F)]:
        check_groups(H,K);check_links(H)
    test_links(F,R)
    check(F);check(R)
def main():
    for n in range(1,5):
        count=0
        for w in exhaustive(n):one(n,w);count+=1
        print('Exhaustive',n,count)
    rng=Random(20261217)
    for n in range(5,9):
        for j in range(2000):one(n,random_history(n,rng,j%4))
        print('Random',n,2000)
    for n in [4,8,16]:
        one(n,irving_leather(n));print('Irving-Leather',n)
    for letters in [((0,1),(0,2),(3,4),(1,3),(0,1)),((0,1),(0,2),(3,4),(0,3),(1,3))]:
        one(5,letters)
        for j in range(4):
            w=letters+tuple((2,5+i) for i in range(j+1))
            one(6+j,w)
    print('Targeted',10)
    for key in sorted(hits):print(key,hits[key])
    assert len(hits)==6 and min(hits.values())>0
if __name__=='__main__':main()
