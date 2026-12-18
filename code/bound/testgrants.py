"""Check additional credits, including signed claims sharing their sources."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import accumulate,permutations
from random import Random
from grants import grant,check_grants

counts=Counter()

def test_grants(H,h,scale):
    from histories import L_lower,L_upper,UNIT,exp_lower
    micro=scale//1000
    V=190*micro  # stress the maximum throughout
    def lower(x):return L_lower(x,scale)
    def upper(x):return L_upper(x,scale)
    def neg(x):
        d=exp_lower(x,scale)
        return (UNIT**2+d-1)//d
    def loss(events):
        return sum(sum(h[H.d[z]-j] for j in range(len(events.intersection(H.line[z]))))
                   for z in H.vertices)
    def gap(a,b):
        return max(0,lower(2*a)+lower(2*b)-2*upper(a+b))
    def square(a,b):
        return Q(a-b,a+b)**2
    def split(p,q):return neg(p)+neg(q)
    def classify(A,C):
        old=H.people[C]&H.people[A]
        assert len(old)==2 and H.past[C]=={A,C}
        for out in H.out[C]:
            p,=old.intersection(out)
            c,=set(out)-old
            assert H.idx[p][C]==2 and H.idx[c][C]==1
            yield (p,c)
    events=defaultdict(dict)
    for C in H.events:
        if H.s[C]!=3 or len(H.past[C])!=2 or len(H.new[C])!=1:continue
        A,=H.past[C]-{C}
        pairs=list(classify(A,C))
        if any(H.d[c]==1 for p,c in pairs):continue
        awards=[grant(H.d[c],H.d[p]) for p,c in pairs]
        events[A][C]=(pairs,sum(awards))
    for A,data in events.items():
        if not any(w for pairs,w in data.values()):continue
        a,q=loss({A}),loss(H.future[A])
        witnesses=[split(a,q)]
        active=set()
        outer=set()
        signed={}
        yfee=Counter()
        assigned=set()
        common=set()
        for C,(pairs,W) in data.items():
            p,r=loss(H.past[C]),loss(H.future[C])
            u=p-a
            x,y=(h[H.d[v]] for v,c in pairs)
            i,j=(h[H.d[v]-1]+h[H.d[c]] for v,c in pairs)
            assert u==i+j
            t=x+y
            k=a-t
            assert k==sum(h[H.d[v]] for v in H.people[A]-H.people[C])
            dc=2*h[1]-t
            signed[C]=r-2*lower(u)+dc
            witnesses.extend((split(p,r),neg(q)+neg(r+a+dc)+neg(p)))
            if W:
                counts['positive awards']+=1
                if W>24*micro:counts['large paired awards']+=1
                if t>k:outer.add(C)
                savings=gap(2*x,2*y)+gap(i,j)+2*gap(t,k)*(t>k)
                proxy=Q(95,100)*(square(x,y)+square(i,j)+2*square(t,k)*(t>k))
                assert savings>=proxy*scale
                if min(H.d[v] for v,c in pairs)<=5:
                    reserved=40 if min(H.d[v] for v,c in pairs)<=4 else 5
                    assert gap(2*x,2*y)>=W+reserved*micro
                    counts['room for parent convexity fee']+=1
                others=[H.d[v] for v in H.people[A]-H.people[C]]
                if 2 in others:
                    if others==[2,2]:
                        assert t<k and 2*gap(t,k)>47*micro
                    else:
                        assert gap(*(2*h[d] for d in others))>47*micro
                    counts['room for peer convexity fee']+=1
                if proxy*scale<W:
                    # A conservative superset of active events.
                    active.add(C)
                    counts['small convexity proxy']+=1
                    assert u<=220*micro and t<=62*micro
                    if W>24*micro:assert u<=181*micro
                    for v,c in pairs:
                        gain=2*h[1]-h[H.d[v]-1]-h[H.d[c]]+h[2]-h[H.d[v]]
                        assert gain>=640*micro
                if savings+max(0,-signed[C])<W:
                    assert split(p,r)<=UNIT
                    counts['individual successful splits']+=1
            # Ordinary singleton claims and their precise gains.
            for v,c in pairs:
                E=H.line[c][2]
                if H.s[E]!=4:continue
                label,=H.S[E]-H.S[C]
                Y=H.line[label][1]
                if H.s[Y]!=4:continue
                if (C,Y) in common:continue
                common.add((C,Y))
                assert H.past[Y]=={A,C,Y}
                n=sum(H.S[H.line[z][2]]==H.S[Y] for b,z in pairs)
                other=H.people[A]-H.people[C]
                x0=next(iter(other))
                d=0
                if H.d[x0]>=2 and H.S[H.line[x0][2]]==H.S[Y]:
                    assigned.add(Y)
                    d=2*h[1]-k
                else:assert n==1
                y0=loss(H.past[Y])-p
                f=loss(H.future[Y])
                yfee[C]+=f-2*lower(y0)+d+n*V
                charge=loss(H.future[Y]|H.past[C])
                assert charge>=f+p+d+2*n*(h[1]-h[2])
                witnesses.extend((split(p+y0,f),neg(r)+neg(charge)+neg(p+y0),
                                neg(q)+neg(r+a+dc)+neg(charge)+neg(p+y0)))
            # The strict-future payment uses only this event and B.
            if C in active and all(H.s[H.line[c][2]]==5 for v,c in pairs):
                for B in H.initial-{A}:
                    if H.future[B]-{B}!=H.future[C]-{C}:continue
                    if not all(H.d[v]>=2 and H.s[H.line[v][2]]==5 for v in H.people[B]):continue
                    pb,qb=loss({B}),loss(H.future[B])
                    assert qb-r==2*h[1]-2*h[2]
                    assert H.people[B].isdisjoint(H.people[A]|H.people[C])
                    value=4*lower(pb)-2*qb+max(0,-signed[C])
                    limit=(300,360,428)[sum(H.d[c]>=3 for v,c in pairs)]
                    if value<=limit*micro+W:
                        assert min(split(p,r),split(pb,qb),
                                   neg(qb)+neg(qb+2*h[1]+2*h[2])+neg(pb+p))<=UNIT
                    counts['shared strict future']+=1
        assert len(outer)<=1
        if not active:continue
        shared=set()
        if len(data)==2:
            C,D=data
            shared={z for z in H.events if H.s[z]==4 and H.past[z]=={A,C,D,z}}
        extra=48*micro*len(active)
        residual=4*lower(a)-2*q-sum(signed.values())-sum(yfee.values())
        if shared:
            assert not assigned and len(shared) in (1,2)
            for C,D in permutations(data):
                dc,dd=(2*h[1]-sum(h[H.d[v]] for v in H.people[A]&H.people[e])
                       for e in (C,D))
                f=loss(H.future[D]|H.past[C])
                base=loss(H.future[D])+loss(H.past[C])+dd
                assert f>=base+2*len(shared)*(320*micro if C in active else 231990*10**9)
                witnesses.append(neg(q)+neg(loss(H.future[C])+a+dc)+neg(f)
                                 +neg(loss(H.past[C]|H.past[D])))
                if len(shared)==2:
                    assert H.future[C]-{C}==H.future[D]-{D}
                    witnesses.append(neg(q)+3*neg(loss(H.future[C])+6*h[1]+2*h[2])
                                     +neg(loss(H.past[C]|H.past[D])))
            ok=residual>2*len(shared)*V+extra
            counts['shared swaps '+str(len(shared))]+=1
        elif assigned:
            assert len(data)==len(assigned)==1
            ok=residual>extra
            counts['assigned chains']+=1
        else:
            ok=all(min(signed[C],0)+yfee[C]+data[C][1] <=
                   gap(*[2*h[H.d[v]] for v,c in data[C][0]])+
                   gap(*[h[H.d[v]-1]+h[H.d[c]] for v,c in data[C][0]])+
                   2*gap(sum(h[H.d[v]] for v,c in data[C][0]),
                         sum(h[H.d[v]] for v in H.people[A]-H.people[C]))*(C in outer)
                   for C in data)
            if common:counts['unassigned chains']+=1
        if not ok:
            assert min(witnesses)<=UNIT
            counts['joint successful splits']+=1

def run(h,scale,each=3000):
    from histories import History,exhaustive,random_history,irving_leather
    check_grants(h)
    def one(n,w):
        H=History(n,w,range(n,2*n))
        R=History(n,tuple(a[::-1] for a in reversed(w)),[p[-1] for p in H.partner[:n]])
        test_grants(H,h,scale);test_grants(R,h,scale)
    for n in range(1,5):
        print('Exhaustive',n,sum(one(n,w) is None for w in exhaustive(n)),flush=True)
    for n in (4,8,16):
        one(n,irving_leather(n))
        print('Irving-Leather',n)
    rng=Random(20261217)
    for n in (5,6,7,8,9,10,12):
        for i in range(each):one(n,random_history(n,rng,i%4))
        print('Random',n,each,flush=True)
    print('Both directions',dict(sorted(counts.items())))
if __name__=='__main__':
    from account import h,unit
    run(h,unit)
