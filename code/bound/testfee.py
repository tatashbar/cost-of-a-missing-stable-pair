"""Test the six-label payment patterns against the actual histories."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from collections import Counter,defaultdict
from random import Random
from histories import History, exhaustive, random_history, irving_leather, transfer_key
from earn import fee

counts=Counter()
def test_fee(H,h,scale):
    def support(v,i):return H.S[H.line[v][i]]
    def claimterm(a):return sum(h[H.d[v]] for v in H.people[a])
    def gain(a,b):
        return sum(h[H.d[v]-sum(e in H.future[b] for e in H.line[v][1:])]-h[H.d[v]] for v in H.people[a])
    def terminal(A,B):
        return all(H.line[v][2] in H.future[B] for v in H.people[A])
    byT=defaultdict(list)
    for e in H.events:
        if H.s[e]==6:
            for v in H.people[e]:
                byT[frozenset(H.S[e])].append((v,transfer_key(H,v,H.idx[v][e])))
    claims=defaultdict(list)
    for T,pairs in byT.items():
        keys=[k for z,k in pairs]
        money=fee(keys)
        if not money:continue
        init={e for e in H.initial if H.S[e]<=T}
        def lines(q,i,p):
            return {z for z,(r,j,w,u) in pairs if q==r and i==j and i+len(w)==p}
        def starts(people):
            return {H.line[z][1] for z in people}
        if money in (100,190,320):
            counts['double '+str(money)]+=1
            assert len(init)==3
            B,=starts(lines('A',2,2))
            A,D=init-{B}
            assert H.future[A]-{A}==H.future[D]-{D}
            assert terminal(B,A) and terminal(B,D)
            assert all(support(v,2)==T for v in H.people[B])
            assert max(H.d[v] for v in H.people[B])>=3
            assert len(lines('D',4,4))+len(lines('F',3,4))>=2
            if money==320:
                assert all(H.d[v]>=3 for v in H.people[B])
                assert sum(H.d[v]>=5 for v in H.people[A]|H.people[D])>=4
            assert gain(A,B)+gain(D,B)>=2*{100:30,190:61,320:94}[money]*(scale//1000)
            for p in (A,D):claims[p].append(('double',2 if money==100 else 4))
            claims[B].append(('single',8))
        elif lines('L',4,5):
            counts['isolated']+=1
            assert money==80 and len(init)==2
            A,B=init
            for a,b in ((A,B),(B,A)):
                x=sorted(H.people[a],key=lambda z:len(support(z,2)))
                assert [len(support(z,2)) for z in x]==[3,3,4,4]
                assert all(len(support(z,3))==5 for z in x[2:])
                assert max(H.d[z] for z in x[2:])>=4
                assert max(H.d[z] for z in x[:2])>=3
                assert gain(a,b)>=2*297*(scale//1000)
                claims[a].append(('single',8))
            assert claimterm(A)+claimterm(B)<=2*377*(scale//1000)
        else:
            assert len(init)==2
            parents=starts(lines('P',4,5))
            if len(parents)==2:
                counts['split']+=1
                assert money==80
                for a,b in (tuple(init),tuple(reversed(tuple(init)))):
                    assert gain(a,b)>=2*206*(scale//1000)
                    assert sorted(len(support(z,2)) for z in H.people[a])==[3,3,5,5]
                    claims[a].append(('single',8))
                continue
            A,=parents
            B,=init-{A}
            out=H.people[A]
            assert all(len(support(z,2))==3 for z in out)
            assert all(len(support(z,2))==5 for z in H.people[B])
            assert len({frozenset(support(z,2)) for z in H.people[B]})==2
            assert terminal(B,A)
            parents4=[z for z in out if H.d[z]>=3 and len(support(z,3))==4 and H.S[H.line[z][3]]<=T]
            assert len(parents4) in (0,2)
            shared=len(parents4)==2
            counts['one parent swap '+str(money)+' shared '+str(shared)]+=1
            assert gain(A,B)>=2*(111 if money==140 else 81)*(scale//1000)
            if money==140:
                assert shared and all(H.d[z]>=4 for z in out) and all(H.d[z]>=3 for z in H.people[B])
            if shared:
                assert all(len(support(z,3)) in (4,5) and support(z,3)<=T for z in out)
            claims[A].append(('sharing',8 if shared else 4))
            claims[B].append(('single',8))
    for a,uses in claims.items():
        assert sum(x for _,x in uses)<=8 and len(set(q for q,_ in uses))==1
        assert max(H.d[v] for v in H.people[a])>=3

def run(h,scale):
    def one(n,w):
        H=History(n,w,range(n,2*n))
        R=History(n,tuple(a[::-1] for a in reversed(w)),[p[-1] for p in H.partner[:n]])
        test_fee(H,h,scale);test_fee(R,h,scale)
    for n in range(1,5):
        print('Exhaustive',n,sum(one(n,w) is None for w in exhaustive(n)),flush=True)
    for n in (4,8,16):
        one(n,irving_leather(n))
        print('Irving-Leather',n)
    rng=Random(20261217)
    for n in range(5,9):
        for i in range(5000):one(n,random_history(n,rng,i%4))
        print('Random',n,5000,flush=True)
    for w in targeted:
        for j in range(1,len(w)+1):one(6,w[:j])
    print('Targeted histories including their prefixes',len(targeted))
    print('Both directions',dict(sorted(counts.items())))

targeted=[
((0,1),(2,3),(0,2),(1,3),(0,1),(2,3),(4,5),(0,4),(1,5),(0,1),(4,5)),
((0,1),(2,3),(0,2),(1,3),(0,1),(2,3),(4,5),(0,4),(2,5),(0,2),(4,5)),
((0,1),(0,2),(1,3),(0,1),(4,5),(2,4),(3,5),(2,3),(0,2,5,1,3,4),(0,1),(4,5)),
((0,1),(0,2),(1,3),(0,1),(4,5),(2,4),(3,5),(4,5)),
((0,1),(0,2),(1,3),(4,5),(2,4),(3,5),(4,5)),
((0,1),(0,2),(3,4),(0,3),(4,5),(1,5),(3,4)),
((0,1),(0,2),(3,4),(1,3),(0,1),(4,5),(3,4),(1,3))]

if __name__=='__main__':
    from account import h,unit
    run(h,unit)
