"""Structural and numerical tests for exchange histories. Python 3.10+, standard library.

Cycles are tuples of men: each receives the next man's current partner.
Number men 0..n-1 and women n..2n-1. A label is the man of a starting
couple in the direction in question. Person IDs survive reversal. Events
are zero-based and indices along lines are one-based. The only relabeling
in the exhaustive test puts every initial matching in identity form.
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations, accumulate
from pathlib import Path
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O so assertions are enabled.")

stats = Counter()


def cycles(n):
    # Cyclic rotations are identical. Distinct orientations are both tested.
    for k in range(2, n + 1):
        for A in combinations(range(n), k):
            for t in permutations(A[1:]):
                yield (A[0],) + t


def advance(p, seen, a):
    q, new = list(p), list(seen)
    for x, y in zip(a, a[1:] + a[:1]):
        if seen[x] & (1 << p[y]):
            return None
        q[x] = p[y]
        new[x] |= 1 << p[y]
    return q, new


def exhaustive(n):
    choices = list(cycles(n))

    def visit(p, seen, word):
        yield word
        for a in choices:
            step = advance(p, seen, a)
            if step is not None:
                yield from visit(*step, word + (a,))

    yield from visit(list(range(n)), [1 << x for x in range(n)], ())


def random_history(n, rng, mode):
    # Bias some samples towards swaps or full initial layers. Include
    # uneven lengths, truncated histories, and cycles of arbitrary size.
    p, seen = list(range(n)), [1 << x for x in range(n)]
    word = []
    if mode == 0:
        row = rng.sample(range(n), n)
        for i in range(1, n, 2):
            a = tuple(row[i-1:i+1])
            p, seen = advance(p, seen, a)
            word.append(a)
    while True:
        for _ in range(24):
            k = 2 if mode <= 1 or rng.randrange(3) == 0 else rng.randint(2, n)
            a = tuple(rng.sample(range(n), k))
            step = advance(p, seen, a)
            if step is not None:
                break
        else:
            swaps = list(combinations(range(n), 2))
            rng.shuffle(swaps)
            for a in swaps:
                step = advance(p, seen, a)
                if step is not None:
                    break
            else:
                break
        p, seen = step
        word.append(a)
        if mode == 3 and rng.randrange(6) == 0:
            break
    return tuple(word)


def irving_leather(n):
    # Irving--Leather rounds as in Section 4 of the paper.
    return tuple((x, x ^ r ^ (r - 1)) for r in range(1, n)
                 for x in range(n) if x < (x ^ r ^ (r - 1)))


class History:
    def __init__(self, n, word, start):
        self.n, self.m, self.word = n, len(word), word
        self.vertices = range(2*n)
        self.events = range(self.m)
        self.label = list(range(n)) + [0]*n
        self.partner = [[] for _ in self.vertices]
        for x, w in enumerate(start):
            self.label[w] = x
            self.partner[x].append(w)
            self.partner[w].append(x)
        self.line = [[None] for _ in self.vertices]
        self.idx = [{} for _ in self.vertices]
        self.S, self.s, self.out, self.people, self.past, self.new = [], [], [], [], [], []
        for e, a in enumerate(word):
            assert len(set(a)) == len(a) >= 2
            parts = [(x, self.partner[y][-1]) for x, y in zip(a, a[1:] + a[:1])]
            who = {z for pair in parts for z in pair}
            assert len(who) == 2*len(a)
            fresh = {x for x in a if len(self.line[x]) == 1}
            assert fresh == {self.label[w] for _, w in parts if len(self.line[w]) == 1}
            past = {e}.union(*(self.past[self.line[x][-1]] for x in a if len(self.line[x])>1))
            self.people.append(who)
            self.past.append(past)
            self.new.append(fresh)
            self.out.append(parts)
            S = set().union(*(set(word[f]) for f in past))
            assert S == {self.label[z] for f in past for z in self.people[f] if z >= n}
            self.S.append(S)
            self.s.append(len(S))
            for x, w in parts:
                for z, t in ((x, w), (w, x)):
                    assert t not in self.partner[z]
                    self.idx[z][e] = len(self.line[z])
                    self.line[z].append(e)
                    self.partner[z].append(t)
        self.d = [len(row)-1 for row in self.line]
        self.future = [{f for f in self.events if e in self.past[f]} for e in self.events]
        self.arr = [[0] for _ in self.vertices]
        self.initial = {e for e in self.events if self.s[e] == 2}
        for z in self.vertices:
            visible = {self.label[z]: 0}
            for i, e in enumerate(self.line[z][1:], 1):
                assert visible.keys() <= self.S[e] and self.s[e] >= i+1
                for t in self.S[e]:
                    visible.setdefault(t, i)
                self.arr[z].append(visible[self.label[self.partner[z][i]]])
        self.parent, self.child = {}, {}
        self.links, self.assign = [], defaultdict(list)


def check_support(H):
    # Ghorbani--Mnich identity tested coefficient by coefficient in h_i.
    q, support = Counter(), Counter()
    for e in H.events:
        for x in H.new[e]:
            assert H.line[x][1] == e
            assert H.future[e] == {f for f in H.events if x in H.S[f]}
            for line in H.line:
                k = sum(f in H.future[e] for f in line[1:])
                q.update(range(len(line)-k, len(line)))
    for z in H.vertices:
        used = set()
        met = {H.label[t] for t in H.partner[z]}
        assert len(met) == H.d[z]+1
        for i, e in enumerate(H.line[z][1:], 1):
            support[i] += H.s[e]
            # Every unit of delay has a distinct label and personal index.
            b = H.label[H.partner[z][i]]
            for j in range(H.arr[z][i], i):
                assert b in H.S[H.line[z][j]]
                assert b not in [H.label[t] for t in H.partner[z][:j+1]]
                assert (j,b) not in used
                used.add((j,b))
        for j,e in enumerate(H.line[z][1:],1):
            unused = H.S[e] - met
            assert len(unused) >= max(0,H.s[e]-H.d[z]-1)
            assert len(unused) + sum(t==j for t,_ in used) == H.s[e]-j-1
            assert all((j,b) not in used for b in unused)
            stats['unused delay units (i>=3)'] += len(unused)*(j>=3)
    assert q == support


def check_meetings(H):
    # Abdul-Hadi arrival inequality.
    for e, pairs in enumerate(H.out):
        s = H.s[e]
        for x, w in pairs:
            for z, t in ((x,w), (w,x)):
                i, j = H.idx[z][e], H.idx[t][e]
                u, v = H.arr[z][i], H.arr[t][j]
                assert 1 <= u <= i and 1 <= v <= j and u + v <= s
                if H.line[z][1] in H.initial and s >= 3:
                    assert v <= s-2


def check_groups(H, R):
    # Ghorbani--Mnich and Abdul-Hadi small supports, parent-child pairs,
    # and the reverse occurrences. Book each occurrence individually.
    claimed = set()

    def claim(z,i,s):
        assert (z,i) not in claimed
        claimed.add((z,i))
        e = R.line[z][i]
        assert R.s[e] >= s
        # A reclaimed deposit must belong to a label never met.
        met = {R.label[q] for q in R.partner[z]}
        assert len(R.S[e]-met) >= max(0,s-H.d[z]-1)

    for e in H.events:
        s, k = H.s[e], len(H.new[e])
        strict = sorted(H.past[e]-{e})
        sizes = [len(H.out[f]) for f in strict]
        if s-k == 3:
            assert sizes in ([2,2],[3],[3,3])
        if s == 2:
            assert k == 2 and not strict and len(H.out[e]) == 2
        if not k or s == 2:
            continue
        if k >= 2:
            assert s >= (4 if k == 2 else k)
        elif s == 3:
            assert sizes == [2] and len(H.out[e]) == 2 and strict[0] in H.initial
            for x,w in H.out[e]:
                p,c = (x,w) if H.idx[x][e]==2 else (w,x)
                assert H.idx[p][e] == 2 and H.idx[c][e] == 1
                assert p not in H.parent and c not in H.child
                H.parent[p], H.child[c] = c,p
                a,d = H.d[p],H.d[c]
                assert (a==2) == (d==1)
                if d >= 2:
                    assert H.line[p][3] == H.line[c][2] and H.s[H.line[c][2]] >= 4
                    claim(c,d-1,a-1)
                    claim(c,d,a)
                stats['parent-child pairs'] += 1
        elif s == 4:
            for z in H.people[e]:
                if H.idx[z][e] == 1:
                    old = [v for v in H.people[e] if (v<H.n)==(z<H.n) and v!=z]
                    assert old and all(H.idx[v][e] in (2,3) for v in old)
                    # Use the old participant who becomes z's partner.
                    # Their next movement agrees, including in long cycles.
                    v = H.partner[z][1]
                    u, d, t = H.idx[v][e], H.d[v], H.d[z]
                    assert u in (2,3) and (d==u) == (t==1)
                    claim(z,t,d-u+2)
                    if t>=2:
                        assert H.line[z][2] == H.line[v][u+1]
                        claim(z,t-1,d-u+1)
                    assert t==1 or u==2 or H.s[H.line[z][2]] >= 5
                    stats['support-4 singleton members'] += 1
        elif s>=5:
            # Every ordinary singleton has a new member on each side.
            x, = H.new[e]
            for z in (x,H.partner[x][0]):
                p = H.partner[z][1]
                y = H.d[p]-H.idx[p][e]+2
                assert (H.d[z]==1)==(y==2)
                if H.d[z]>=2:
                    claim(z,H.d[z],y)
                    claim(z,H.d[z]-1,y-1)


def check_links(H):
    # Abdul-Hadi's support-four classification. Every nonterminal
    # nonparent output at support four must be linked or assigned once.
    requests = defaultdict(lambda: defaultdict(list))
    for a in sorted(H.initial):
        for x,w in H.out[a]:
            assert (H.d[x]==1) == (H.d[w]==1)
            if H.d[x]==1:
                stats['terminal outputs'] += 1
                continue
            e = H.line[x][2]
            assert e == H.line[w][2]
            assert (x in H.parent) == (w in H.parent) == (H.s[e]==3)
            if x in H.parent:
                continue
            assert H.s[e]>=4
            if H.s[e]==4:
                requests[e][a].append((x,w))
    used = set()
    for e, rows in requests.items():
        init = H.initial & H.past[e]
        if len(init)==2:
            a,b = sorted(init)
            assert rows.keys()==init and len(rows[a])==len(rows[b])
            for A,B in zip(rows[a],rows[b]):
                assert not used.intersection(A+B)
                used.update(A+B)
                H.links.append((a,b,A,B,e))
        else:
            assert len(init)==1 and rows.keys()==init
            a, = init
            f, = [f for f in H.past[e] if H.new[f] and H.s[f]==4]
            assert H.S[f]==H.S[e] and H.initial & H.past[f]=={a}
            for A in rows[a]:
                assert not used.intersection(A)
                used.update(A)
                H.assign[f].append(A)
    for f,outputs in H.assign.items():
        assert len(outputs) <= len(H.new[f]) <= 2
        stats['assigned outputs'] += len(outputs)
    mult = Counter((a,b) for a,b,_,_,_ in H.links)
    assert all(k<=2 for k in Counter(j for a,b,_,_,_ in H.links for j in (a,b)).values())
    H.double = {pair for pair,k in mult.items() if k==2}
    for a,b in H.double:
        assert H.future[a]-{a} == H.future[b]-{b}
    for a,b,A,B,e in H.links:
        if mult[a,b]==1:
            assert all(H.d[z]<=2 or H.s[H.line[z][3]]>=5 for z in A+B)
            stats['single edges'] += 1
    # A single link exchanges two outputs. Each new couple has one
    # member from each side of the link, and these partners stop together.
    H.singles = defaultdict(dict)
    for a,b,A,B,e in H.links:
        if (a,b) not in H.double:
            assert len(H.out[e]) == 2
            for x,w in H.out[e]:
                assert (x in A and w in B) or (x in B and w in A)
                assert (H.d[x]==2) == (H.d[w]==2)
            assert sum(H.d[z]==2 for z in A) == sum(H.d[z]==2 for z in B)
            H.singles[a][b] = H.singles[b][a] = e
    H.flat = {a for a,adj in H.singles.items() if len(adj)==2 and
              all(H.d[z]==2 for z in H.people[a])}
    for a in H.flat:
        strict = H.future[a]-{a}
        assert len(strict)==2 and strict==set(H.singles[a].values())
        assert all(H.future[e]=={e} and len(H.out[e])==2 and
                   all(H.d[z]==2 for z in H.people[e]) for e in strict)
    stats['flat swaps'] += len(H.flat)
    stats['double edges'] += len(H.double)


def test_links(H,R):
    """Check terminal single links, cross-direction transfers and the remaining graph."""
    for A in (H,R):
        A.stopped = set()    # exchanges on stopped single links in this direction
        A.direct = set()     # an adjacent initial swap alone succeeds in these cases
        A.coupon = set()     # initial swaps whose gaps supply the opposite direction
        A.kept = []          # links covered by the star or double-edge estimates
        A.Jregular = None
    for A,B in ((H,R),(R,H)):
        reverse = lambda i: A.m-1-i
        for a,b,left,right,e in A.links:
            if (a,b) in A.double or any(A.d[z]>2 for z in left+right):
                A.kept.append((a,b,left,right,e))
                continue
            assert e not in A.stopped and e not in A.direct
            assert A.past[e] == {a,b,e} and A.future[e] == {e}
            assert set(left+right) == A.people[e]
            assert all(A.d[z]==2 for z in A.people[e])
            others = {u:A.people[u]-A.people[e] for u in (a,b)}
            for u,o in others.items():
                assert len(o)==2
                if any(A.d[z]==1 for z in o):
                    assert all(A.d[z]==1 for z in o)
                    assert A.future[u]=={u,e}
                    # p_u=h_1+h_2, q_u=2(h_1+h_2).
                    A.direct.add(e)
            if e in A.direct:
                stats['stopped links with immediate branch'] += 1
                continue
            A.stopped.add(e)
            p = reverse(e)
            assert p not in B.coupon and p in B.initial
            B.coupon.add(p)
            assert B.future[p] == {p,reverse(a),reverse(b)}
            assert all(B.d[z]==2 for z in B.people[p])
            assert not (B.people[p] & B.parent.keys())
            assert not any(B.people[p].intersection(o) for out in B.assign.values() for o in out)
            # The four outside participants each lose just one change
            # of index >=2 in p_e. All four inside lose indices 1,2.
            assert not others[a].intersection(others[b])
            for u,o in others.items():
                r = reverse(u)
                assert B.future[r] == {r}
                assert all(A.d[z]>=2 for z in o)
                f, = {B.line[z][B.idx[z][r]-1] for z in o}
                assert f!=p and B.S[p].isdisjoint(B.S[f])
                assert B.S[r] == B.S[p] | B.S[f]
                if B.s[r]==4:
                    assert f in B.initial and B.singles[p][f]==r
                    assert all(B.d[z]==2 for z in B.people[r])
                else:
                    assert B.s[r]>=5
            stats['opposite gap transfers'] += 1
    for A in (H,R):
        assert not A.coupon.intersection(u for a,b,*_ in A.kept for u in (a,b))
        degree = Counter(u for a,b,*_ in A.kept for u in (a,b))
        used = set()
        for a,b,left,right,e in A.kept:
            if (a,b) in A.double:
                assert degree[a]==degree[b]==2
                continue
            k = sum(A.d[z]>2 for z in left)
            assert 1<=k<=2 and k==sum(A.d[z]>2 for z in right)
            for u,o in ((a,left),(b,right)):
                assert A.d[o[0]]>=2 and A.d[o[1]]>=2
                if any(A.d[z]==1 for z in A.people[u]):
                    assert degree[u]==1
                elif k==1:
                    assert not used.intersection(o)
                    used.update(o)
                    stats['disjoint mixed outputs'] += 1
            if min(degree[a],degree[b])==1:
                stats['remaining links incident to degree one'] += 1
    if not H.m or any(H.d[z] not in (0,2) or
            (H.d[z] and (H.line[z][1] not in H.initial or R.line[z][1] not in R.initial))
            for z in H.vertices):
        return
    # All active people start and finish in swaps and have degree two.
    # Each component is a cycle. Its count is the trace of [[1,1],[1,2]]^m.
    low = set(H.initial)
    high = set(H.events)-low
    assert high == {H.m-1-u for u in R.initial}
    assert all(len(H.future[u])==3 for u in low)
    assert all(len(H.past[u])==3 for u in high)
    J = 1
    while low:
        component = {min(low)}
        while True:
            nxt = component.union(*(H.past[u] | H.future[u] for u in component))
            if component==nxt:
                break
            component = nxt
        m = len(component & low)
        assert m>=2 and m==len(component & high)
        low.difference_update(component)
        f,g = 2,3
        for _ in range(m):
            f,g = g,3*g-f
        assert f*f<=7**m
        J *= f
        stats['regular two-level components'] += 1
    H.Jregular = R.Jregular = J


def as_mask(events):
    return sum(1<<e for e in events)


UNIT = 10**40


@lru_cache(maxsize=100000)
def exp_lower(a, scale):
    """Lower bound times UNIT for exp(a/(2 scale)), a nonnegative."""
    assert a >= 0 and scale > 0
    value = UNIT
    for k in range(128,0,-1):
        value = UNIT + value*a//(2*scale*k)
    return value


def check_donor_signs(H,h,scale,lines,up,down,loss,J,full,upper,linked,crosses):
    """Test the ordinary donor and shared-swap surpluses simultaneously."""
    from account import V
    by_parent=defaultdict(list)
    for Y,C in H.donor_parent.items():
        A,=H.past[C]-{C}
        by_parent[A].append((C,Y,H.donor_count[Y]))
    for A,claims in by_parent.items():
        a,q = loss(1<<A),loss(up[A])
        full_gap = 4*L_lower(a,scale)-2*q
        witnesses=[upper(a)+upper(q)]
        differences={}
        signed=Counter()
        assigned=set()
        for C,Y,k in claims:
            assert k in (1,2) and H.past[Y]=={A,C,Y}
            old=H.people[A]&H.people[C]
            other=H.people[A]-old
            children=H.people[C]-old
            assert all(H.d[z]>=2 for z in children)
            assert all(H.d[z]>=3 for z in old)
            assert k==sum(H.S[H.line[z][2]]==H.S[Y] for z in children)
            p,r = loss(down[C]),loss(up[C])
            u=p-a
            dc=2*h[1]-sum(h[H.d[z]] for z in old)
            differences[C]=r-2*L_lower(u,scale)+dc
            y,f = loss(down[Y])-p, loss(up[Y])
            assert y>0 and len(H.new[Y])==1
            if H.assign.get(Y):
                out,=H.assign[Y]
                assert set(out)==other and A not in linked
                assert all(H.line[z][2] in H.future[Y] for z in out)
                assigned.add(Y)
                d=2*h[1]-sum(h[H.d[z]] for z in other)
            else:
                assert k==1 and len(H.out[Y])==2
                assert y<=4*h[1] and 100*(y-2*h[1])<=248*p
                if p<212*10**12:
                    # At most one old member stops at this swap.
                    assert sum(H.d[z]==1 for z in H.people[Y]-H.people[C])<=1
                    assert 100*(y-h[1]-h[2])<=248*p
                if p<138*10**12:
                    assert all(H.d[z]>=2 for z in H.people[Y]-H.people[C])
                    assert 10*(y-2*h[2])<=18*p
                    if p<62*10**12:stats['unassigned chains with p below .031']+=1
                d=0
            signed[C] += f-2*L_lower(y,scale)+d+k*V
            assert loss(up[Y]|(1<<A))>=f+a+d
            charge=loss(up[Y]|down[C])
            assert charge>=f+p+d+2*k*(h[1]-h[2])
            assert charge>=f+p+d+k*(2*h[1]-p)
            # Exact ideal partitions in both orders of testing the chain.
            assert J(full)==(J(full&~up[C])+J(full&~up[Y]&~down[C])+J(full&~down[Y]))
            assert J(full)==(J(full&~up[A])+J(full&~up[C]&~(1<<A))
                             +J(full&~up[Y]&~down[C])+J(full&~down[Y]))
            witnesses.extend((upper(p)+upper(r),upper(p+y)+upper(f),
                              upper(q)+upper(r+a+dc)+upper(p),
                              upper(r)+upper(charge)+upper(p+y),
                              upper(q)+upper(r+a+dc)+upper(charge)+upper(p+y)))
            stats['assigned donor chains' if d else 'unassigned donor chains']+=1
        assert len(assigned)<=1
        cross=A in crosses
        if cross:
            assert not assigned and len(crosses[A])==1
            stats['ordinary donor overlapping a shared swap']+=1
        # When a shared swap draws a stopping reserve the ordinary
        # chains keep their usual reduced-gap condition.
        if cross and not any(e in H.stop_reserves for e in H.events if H.past[e]=={A,e}):
            CD=[e for e in H.events if H.past[e]=={A,e} and H.s[e]==3]
            assert len(CD)==2 and set(differences)<=set(CD)
            for C,D in permutations(CD):
                p,r=loss(down[C]),loss(up[C])
                dc=2*h[1]-sum(h[H.d[z]] for z in H.people[C]&H.people[A])
                differences[C]=r-2*L_lower(p-a,scale)+dc
                witnesses.extend((upper(p)+upper(r),upper(q)+upper(r+a+dc)+upper(p),
                                  upper(q)+upper(r+a+dc)+upper(loss(up[D]|down[C]))
                                  +upper(loss(down[C]|down[D]))))
            ok=full_gap-sum(differences.values())-sum(signed.values())>2*V
        elif assigned:
            assert len(differences)==1 and not cross
            ok=full_gap-sum(differences.values())-sum(signed.values())>0
        else:
            ok=all(min(v,0)+signed[C]<=0 for C,v in differences.items())
        if ok:
            stats['donor surpluses certified together']+=1
        else:
            assert min(witnesses)<=UNIT
            stats['donor orders with a successful split']+=1


def check_child_payments(H,h,scale,lines,up,down,loss,J,full,upper,linked):
    """Check all support-four second changes by children and their funding."""
    from account import V
    assert 0<=V<=190*10**12 and h[1]-h[2]>=20663*10**10
    H.grants,H.stop_reserves = set(),{}
    H.cross_claims,H.gap_units = 0,0
    H.donor_parent = {}
    H.donor_count = Counter()
    donors = set()
    crosses = defaultdict(lambda:defaultdict(set))
    for c,p in H.child.items():
        if H.d[c]<2:
            continue
        C,F = H.line[c][1:3]
        if H.s[F]!=4:
            continue
        A = H.line[p][1]
        y, = H.S[F]-H.S[C]
        D = H.line[y][1]
        assert H.new[D]=={y} and D in H.past[F]
        if H.s[D]==4:
            assert H.past[D]=={A,C,D}
            donor = y if c<H.n else H.partner[y][0]
            assert donor not in donors and H.line[donor][1]==D and donor not in H.child
            donors.add(donor)
            assert c not in H.grants
            H.grants.add(c)
            H.cross_claims += 1
            sibling, = (H.people[C]-H.people[A])-{c}
            if H.d[sibling]==1:
                assert C not in H.stop_reserves
                H.stop_reserves[C]=1
                stats['one-stop reserve for an ordinary singleton'] += 1
            else:
                assert H.donor_parent.setdefault(D,C)==C
                H.donor_count[D]+=1
                assert H.donor_count[D]<=2
                H.gap_units+=1
                stats['signed gap grants involving a singleton'] += 1
            stats['ordinary singleton donor payments'] += 1
            stats['donations before second change'] += int(D!=F)
            continue
        assert H.s[D]==3 and H.past[D]=={A,D} and A not in linked
        assert H.past[F]=={A,C,D,F} and len(H.out[F])==2
        left, = [o for o in H.out[C] if c in o]
        right, = [o for o in H.out[D] if set(o)<=H.people[F]]
        assert H.people[F]==set(left+right)
        for e,o in ((C,left),(D,right)):
            assert all(H.line[z][H.idx[z][e]+1]==F for z in o)
        crosses[A][F].add(c)
    for A,swaps in crosses.items():
        CD = [f for f in H.events if H.past[f]=={A,f} and H.s[f]==3]
        assert len(CD)==2 and all(len(ends)==2 for ends in swaps.values())
        k = len(swaps)
        assert k in (1,2) and len(set.union(*(H.people[f] for f in swaps)))==4*k
        stats['pairs of exceptional events with '+str(k)+' shared swaps'] += 1
        due = {z for pair in swaps.values() for z in pair}
        assert due.isdisjoint(H.grants) and len(due)==2*k
        H.grants.update(due)
        H.cross_claims += len(due)
        stops = {e:sum(H.d[z]==1 for z in H.people[e] if H.idx[z][e]==1) for e in CD}
        if any(stops.values()):
            assert k==1 and max(stops.values())==1
            payer = next(e for e in CD if stops[e])
            assert payer not in H.stop_reserves
            assert len(due)==2
            H.stop_reserves[payer] = 2
            stats['claims on one-stopping-child reserves'] += len(due)
        else:
            H.gap_units += 2*k
            stats['claims on signed residuals'] += len(due)
        # In each order check both the actual ideal partition and the
        # savings after earlier inclusions. All loss() values are doubled.
        a,q = loss(1<<A),loss(up[A])
        witnesses = [upper(a)+upper(q)]
        for C,D in permutations(CD):
            old = H.people[A]&H.people[C]
            assert len(old)==2 and H.people[C].isdisjoint(H.people[D])
            u = loss(down[C])-a
            cost_all = loss(down[C]|down[D])
            assert cost_all==loss(down[D])+u
            first = 2*h[1]-sum(h[H.d[z]] for z in old)
            last = 2*h[1]-sum(h[H.d[z]] for z in H.people[A]&H.people[D])
            assert loss(up[C]|(1<<A))>=loss(up[C])+a+first
            bonus = 0
            for f in swaps:
                people = H.people[f]&H.people[C]
                assert len(people)==2 and all(H.d[z]-int(z in old)>=2 for z in people)
                parent, = people & old
                bonus += 2*h[1]-sum(h[H.d[z]-int(z in old)] for z in people)
                bonus += h[2]-h[H.d[parent]]
                assert all(lines[z]&~up[D]&~(1<<A)==1<<C for z in people)
            assert bonus>=2*23199*10**10*k
            assert loss(up[D]|down[C])>=loss(up[D])+a+last+u+bonus
            assert J(full)==(J(full&~up[A])+J(full&~up[C]&~(1<<A))
                             +J(full&~up[D]&~down[C])+J(full&~down[C]&~down[D]))
            witnesses.append(upper(loss(down[C]))+upper(loss(up[C])))
            omitted = upper(q)+upper(loss(up[C])+a+first)
            witnesses.append(omitted+upper(loss(down[C])))
            witnesses.append(omitted+upper(loss(up[D])+a+last+u+2*23199*10**10*k)+upper(cost_all))
            stats['shared-swap orders'] += 1
        if k==2:
            C,D=CD
            assert H.future[C]-{C}==H.future[D]-{D}
            assert loss(up[C])==loss(up[D])
            cut=up[C]|up[D]|(1<<A)
            value=loss(up[C])+6*h[1]+2*h[2]
            assert value==loss(cut)
            assert J(full)==J(full&~up[A])+3*J(full&~cut)+J(full&~down[C]&~down[D])
            witnesses.append(upper(q)+3*upper(value)+upper(cost_all))
            stats['equal strict futures at two shared swaps'] += 1
        if not any(stops.values()):
            assert all(100*h[H.d[z]-1]<=148*h[H.d[z]]+806*10**12 for z in H.people[A])
            u_sum=sum(loss(down[e])-a for e in CD)
            assert 100*u_sum<=4*148*10**12*100+148*a
            # The proof requires the signed values of v_C and v_D.
            # Subtract upper bounds on 2v, retaining any negative sign.
            residual = 4*L_lower(a,scale)-2*q
            for e in CD:
                discount = 2*h[1]-sum(h[H.d[z]] for z in H.people[e]&H.people[A])
                twice_v = loss(up[e])-2*L_lower(loss(down[e])-a,scale)+discount
                residual -= twice_v
                stats['strictly negative signed v values'] += int(twice_v<0)
            # This is a conditional estimate in a minimal counterexample.
            # If it is not certified directly, certify a permitted split.
            if residual>2*k*V:
                stats['direct signed residual certificates'] += 1
            else:
                assert min(witnesses)<=UNIT
                stats['signed residual cases with a successful split'] += 1
    check_donor_signs(H,h,scale,lines,up,down,loss,J,full,upper,linked,crosses)
    assert H.grants=={z for z in H.child if H.d[z]>=2 and H.s[H.line[z][2]]==4}


def cffp_jensen(H,a,scale):
    from linkcheck import J
    b,C,e,parent=H.cffp[a]
    i,p=[sorted(min(6,H.d[z])-2 for z in H.people[a]&H.people[t]) for t in (e,C)]
    if p[0]==0:return int(J(*i)*scale)
    if p[1]==4:
        use=(40 if p[0]<=2 else 5 if p[0]==3 else 0)*10**12
        assert use<=J(*p)*scale
        return int(J(*i)*scale)+use
    u,v,x,y=sorted(i+p)
    return int((J(u,y)+J(v,x))*scale)

def check_branches(H, h, scale):
    # Exact ideal counts by include/exclude at a middle event. Check
    # every single-event split and every ordered list of 1..4 initial swaps.
    full = (1<<H.m)-1
    down, up = [list(map(as_mask, rows)) for rows in (H.past,H.future)]
    lines = [as_mask(row[1:]) for row in H.line]
    W = list(accumulate(h))

    @lru_cache(None)
    def J(mask):
        if not mask:
            return 1
        pivot = ((mask & -mask).bit_length() + mask.bit_length())//2 - 1
        r = mask >> pivot
        e = pivot + (r & -r).bit_length()-1
        return J(mask & ~down[e])+J(mask & ~up[e])

    @lru_cache(None)
    def loss(mask):
        # Twice the actual potential loss, in units of h.
        return sum(W[d]-W[d-(mask&line).bit_count()] for d,line in zip(H.d,lines))

    def upper(a):
        # Round the reciprocal of the lower bound upwards on the same grid.
        b = exp_lower(a,scale)
        return (UNIT**2+b-1)//b

    total = J(full)
    H.good = None
    for e in H.events:
        assert total == J(full & ~down[e])+J(full & ~up[e])
        if H.good is None and upper(loss(down[e]))+upper(loss(up[e])) <= UNIT:
            H.good = 1
    p = {a: loss(1<<a) for a in H.initial}
    for a in H.flat:
        assert p[a] == 4*h[2] and loss(up[a]) == 4*h[1]+8*h[2]
    for e in H.direct:
        a,b = sorted(H.past[e]-{e})
        for u in (a,b):
            if any(H.d[z]==1 for z in H.people[u]):
                assert upper(p[u])+upper(loss(up[u]))<=UNIT
    for (a,b),forced in H.forced.items():
        assert all(lines[z]&~up[b]==1<<a for z in forced)
        extra = sum(h[1]-h[H.d[z]] for z in forced)
        third = H.third_forced[a,b]
        assert set(third).isdisjoint(forced)
        assert all(lines[z]&~up[b]==(1<<a)|(1<<H.line[z][2]) for z in third)
        extra += sum(h[2]-h[H.d[z]] for z in third)
        assert loss(up[b]|(1<<a))>=loss(up[b])+p[a]+extra
        if b in H.singles[a]:
            e = H.singles[a][b]
            minimum = 232 if any(H.d[z]==2 for z in H.people[e]) else 257
            minimum += len(third)*25
            assert len(forced) in (2,4)
            if a in H.advanced:
                j,b4,ell=H.advanced[a]
                minimum = 513+15*b4 if len(forced)==4 else 307+15*j
            elif len(forced)==4:
                minimum += 206
            higher=sum(H.d[z]>=4 for z in H.people[e])
            short=any(H.d[z]==2 for z in H.people[e])
            minimum += 15*(int(higher==2) if short else
                           max(0,higher-2) if H.special_count[a]==4 else 0)
        else:
            minimum = 413 if len(forced)==4 else 206
        assert extra>=2*minimum*10**12
        stats['ordered special five-label savings'] += 1
    # For a double link the first two omission classes contribute
    # 2 and 1 copies of the same subproblem, in either order.
    for a,b in H.double:
        for x,y in ((a,b),(b,a)):
            common = full & ~(up[x] | up[y])
            assert (full & ~up[x]) == common | (1<<y)
            assert (full & ~(up[y] | (1<<x))) == common
            assert J(full & ~up[x]) == 2*J(common)
            assert total == 3*J(common) + J(full & ~(1<<x) & ~(1<<y))
            assert loss(up[x] | (1<<y)) == loss(up[x]) + 4*h[1]
            stats['double-edge orders'] += 1
        people=H.people[a]|H.people[b]
        assert len(people)==8
        second={H.line[z][2] for z in people}
        assert all(H.s[e]==4 for e in second)
        active={z for z in people if H.d[z]>=3 and H.s[H.line[z][3]]==4}
        assert len(active)%2==0
        charge=sum(L_lower(4*h[H.d[z]],scale) for z in people)-4*loss(up[a])
        due=sum(double_due(H,z,15746*10**10) for z in people)
        if len(active)==8:
            allin=as_mask(second)|(1<<a)|(1<<b)
            assert all(H.past[e]=={a,b,e} for e in second)
            assert len(second) in (1,2)
            assert all(allin&down[H.line[z][3]]==allin for z in people)
            assert total==(2+2**len(second))*J(common)+J(full&~allin)
            assert loss(allin)==sum(h[H.d[z]]+h[H.d[z]-1] for z in people)
            assert charge>due or 3*upper(loss(up[a]))+upper(loss(allin))<=UNIT
            stats['complete second layers on four labels']+=1
        else:
            assert len(active)<=6
            assert charge>due or 3*upper(loss(up[a]))+2*upper(p[a]+p[b])<=2*UNIT
            stats['partly filled double links']+=1
    for size in range(1,min(4,len(H.initial))+1):
        for seq in permutations(sorted(H.initial),size):
            earlier = included = subtotal = estimate = 0
            for a in seq:
                delete = up[a] | earlier
                assert not up[a] & earlier
                subtotal += J(full & ~delete)
                forced = []
                for u,v,A,B,_ in H.links:
                    if a==v and (1<<u)&earlier:
                        forced.extend(A)
                    if a==u and (1<<v)&earlier:
                        forced.extend(B)
                assert len(set(forced)) == len(forced)
                assert all((lines[z] & ~up[a]) == (1<<H.line[z][1]) for z in forced)
                extra = sum(h[1]-h[H.d[z]] for z in forced)
                assert extra >= len(forced)*(h[1]-h[2])
                assert loss(delete) >= loss(up[a])+included+extra
                if H.good is None:
                    # Only the savings from linked earlier outputs are used.
                    estimate += upper(loss(up[a])+included+extra)
                earlier |= 1<<a
                included += p[a]
            assert loss(earlier)==included
            assert subtotal+J(full & ~earlier)==total
            if H.good is None and estimate+upper(included) <= UNIT:
                H.good = size
            stats['ordered lists size '+str(size)] += 1
    # Test first omissions followed by one or two exceptional events.
    # The preceding list argument already checks all original omissions.
    linked={a for i,j,*_ in H.links for a in (i,j)}
    check_child_payments(H,h,scale,lines,up,down,loss,J,full,upper,linked)
    extra={}
    for A in H.initial:
        for out in H.out[A]:
            if out[0] not in H.parent:
                continue
            C=H.line[out[0]][2]
            assert down[C] == (1<<A)|(1<<C)
            assert not (up[C] & (1<<A))
            assert loss(1<<A) == sum(h[H.d[z]] for z in H.people[A])
            old = sum(h[H.d[z]] for z in out)
            other = loss(1<<A)-old
            savings = 2*h[1]-old
            u = loss(down[C])-loss(1<<A)
            assert u == sum(h[H.d[z]-1]+h[H.d[H.parent[z]]] for z in out)
            assert loss(up[C]|(1<<A)) >= loss(up[C])+2*h[1]+other
            assert J(full)==J(full&~up[A])+J(full&~up[C]&~(1<<A))+J(full&~down[C])
            deg=sorted(H.d[H.parent[z]] for z in out)
            stats['exceptional events']+=1
            if deg[0]==1:
                bound = (4*h[1]+2*h[2] if deg[1]==1 else
                         2*h[1]+2*h[2] if deg[1]==2 else 2*h[1]+h[2])
                assert loss(down[C])>=bound
                stats['stopped child']+=1
                continue
            assert u<=4*h[2]
            assert 10*u<=18*old+20*h[2]
            if A in linked or A in H.special or A in H.peeruses:
                assert A not in extra
                extra[A]=(C,u,savings)
                stats['exceptional events on linked or special swaps']+=1
    # Assignments to singletons and the extra split on an assigned event.
    potential=Counter()
    for e in H.events:
        if not (len(H.new[e])==1 and H.s[e]>=4):
            continue
        stats['ordinary singleton events']+=1
        single,=H.new[e]
        fresh=[single,H.partner[single][0]]
        amount=0
        for z in fresh:
            t=H.d[z]
            old=H.partner[z][1]
            j=H.idx[old][e]
            y=H.d[old]-j+2
            assert j>=2 and y>=2 and (t==1)==(y==2)
            assert H.idx[z][e]==1 and old not in fresh
            amount+=h[t]+h[y-1]
            if t>=2:
                assert H.line[z][2]==H.line[old][j+1]
                assert len({q for event in H.future[e] for q in H.word[event]})>=y
                assert len({q for event in H.future[H.line[z][2]] for q in H.word[event]})>=y-1
        assert amount<=loss(down[e])
        if e in H.donor_parent:
            c=H.donor_parent[e]
            assert down[e]==down[c]|(1<<e) and c not in H.stop_reserves
            assert amount<=loss(down[e])-loss(down[c])
            stats['donors charged after exceptional include']+=1
        if H.assign.get(e):
            out,=H.assign[e]
            A=H.line[out[0]][1]
            assert A not in linked
            potential[A]+=1
            assert potential[A]==1
            assert len(H.past[e])==3 and A in H.past[e]
            C,=H.past[e]-{A,e}
            assert H.s[C]==3 and H.past[C]=={A,C}
            assert set(out).isdisjoint(H.people[C])
            assert all(H.line[z][2] in H.future[e] for z in out)
            assert all(lines[z]&~up[e]==1<<A for z in out)
            assert amount<=loss(down[e])-loss(1<<A)
            old=sum(h[H.d[z]] for z in out)
            assert loss(up[e]|(1<<A))>=loss(up[e])+2*h[1]+loss(1<<A)-old
            assert J(full)==J(full&~up[A])+J(full&~up[e]&~(1<<A))+J(full&~down[e])
            stats['assigned singleton events']+=1
            if set(out).isdisjoint(H.people[e]):
                stats['assigned singleton omitting its assigned output']+=1
    # Check every order for every nonempty subset of up to two appended
    # exceptional events, even without the degree and gap restrictions.
    if extra:
        lists = [seq for size in range(1,min(3,len(linked))+1)
                 for seq in permutations(sorted(linked),size)]
        lists += [seq for seq in H.forced if seq not in lists]
        for seq in lists:
            active=set(seq)&extra.keys()
            for count in range(1,min(2,len(active))+1):
                for order in permutations(sorted(active),count):
                    earlier=as_mask(seq)
                    before=J(full&~earlier)
                    included=sum(loss(1<<A) for A in seq)
                    assert loss(earlier)==included
                    subtotal=0
                    for A in order:
                        C,u,savings=extra[A]
                        assert not up[C]&earlier
                        subtotal+=J(full&~up[C]&~earlier)
                        assert loss(up[C]|earlier)>=loss(up[C])+included+savings
                        earlier|=1<<C
                        included+=u
                        assert loss(earlier)==included
                    assert before==subtotal+J(full&~earlier)
                    stats['appended lists of length '+str(count)]+=1
    # Check the shared-future split and the signed credit from C.  The
    # gap of the parent swap is not used here.
    claimed = set()
    for B,(A,C,k,j3) in H.common.items():
        assert C not in claimed
        claimed.add(C)
        assert H.future[B]-{B}==H.future[C]-{C}
        assert loss(up[C])==loss(up[B])-2*(h[1]-h[2])
        assert loss(up[C]|(1<<B))==loss(up[B])+2*(h[1]+h[2])
        assert loss(down[C]|down[B])==loss(down[C])+p[B]
        assert J(full)==(J(full&~up[B])+J(full&~up[C]&~down[B])
                         +J(full&~down[C]&~down[B]))
        children = H.people[C]-H.people[A]
        assert children.isdisjoint(H.grants)
        assert C not in H.stop_reserves
        assert all(H.d[z]>=2 and H.s[H.line[z][2]]==5 for z in children)
        old = sum(h[H.d[z]] for z in H.people[A]&H.people[C])
        assert old<=2*h[3] and p[B]<=4*h[2]
        u = loss(down[C])-p[A]
        assert u<=4*h[2] and 10*u<=18*old+20*h[2]
        assert 2*h[1]-p[B]>(133+50*k)*10**12
        # Twice v is bounded above. Its negative part augments 4z_B.
        v = loss(up[C])-2*L_lower(u,scale)+2*h[1]-old
        balance = 4*L_lower(p[B],scale)-2*loss(up[B])+max(0,-v)
        from grants import grant
        n=sum(grant(H.d[z],H.d[H.child[z]])>0 for z in children)
        assert 10*u<=18*old+20*(13994-2538*j3-1500*n)*10**10
        target=((300,360,428)[j3]+24*n)*10**12
        stats['higher common-future payments']+=1
        if balance>target:
            stats['common-future payments from signed gaps'] += 1
        else:
            first = upper(loss(up[B]))
            split = first+upper(loss(up[B])+2*(h[1]+h[2]))+upper(p[B]+loss(down[C]))
            assert min(split,first+upper(p[B]))<=UNIT
            stats['common-future cases with a successful split'] += 1
    # Extra third-change savings when an exceptional event meets an active link.
    for a,(b,C,e,parent) in H.cffp.items():
        from linkcheck import demand,extra as inc
        assert lines[parent]&~up[b]==(1<<a)|(1<<C)
        left,right=H.people[e]&H.people[a],H.people[e]&H.people[b]
        assert len(left)==len(right)==2
        spend_a=sum(h[1]-h[H.d[z]] for z in left)+h[2]-h[H.d[parent]]
        spend_b=sum(h[1]-h[H.d[z]] for z in right)
        assert loss(up[b]|(1<<a))>=loss(up[b])+p[a]+spend_a
        assert loss(up[a]|(1<<b))>=loss(up[a])+p[b]+spend_b
        if a not in extra:
            assert C not in H.stop_reserves and C not in H.donor_parent.values()
            stats['CFFP payments from unused mixed reserves']+=1
            continue
        assert extra[a][0]==C
        parts={};attached=[];witnesses=[]
        for v in (a,b):
            q=loss(up[v]);parts[v]=4*L_lower(p[v],scale)-2*q
            witnesses.append(upper(p[v])+upper(q))
            if v in extra:
                f,u,discount=extra[v]
                twov=loss(up[f])-2*L_lower(u,scale)+discount
                parts[v]-=max(0,twov)
                if v==a and max(H.d[z] for z in H.people[C]&H.people[a])<=5:
                    twosigned=max(0,-twov)
                witnesses.extend((upper(p[v]+u)+upper(loss(up[f])),
                    upper(q)+upper(p[v]+discount+loss(up[f]))+upper(p[v]+u)))
                attached.append((f,u,discount))
        for x,y,spend in ((a,b,spend_a),(b,a,spend_b)):
            for order in permutations(attached):
                omit=upper(loss(up[x]))+upper(p[x]+spend+loss(up[y]))
                totalinc=p[x]+p[y]
                witnesses.append(omit+upper(totalinc))
                for f,u,discount in order:
                    omit+=upper(totalinc+discount+loss(up[f]))
                    totalinc+=u
                    witnesses.append(omit+upper(totalinc))
        terminal=any(H.d[z]==1 for z in H.people[b])
        row=tuple(min(H.d[z],6)-2 for z in left)
        due=(demand(row)+(sum(inc[i] for i in row)+max(inc)*(2-row.count(0)) if not terminal else 0))*scale
        available=(11*parts[a]+5*parts[b])//16+cffp_jensen(H,a,scale)
        if terminal:available+=100*10**12
        if max(H.d[z] for z in H.people[C]&H.people[a])<=5:available+=twosigned//2
        if available>due+H.cffp_cost:
            stats['CFFP payments with continuing children']+=1
        else:
            assert min(witnesses)<=UNIT
            stats['CFFP covered by a successful test']+=1
    # In a minimal counterexample the reduced gaps of each special pair
    # must pay for the five-label transfer and any surviving single link.
    # Use lower bounds for those gaps. If the comparison does not hold,
    # exhibit a successful event or list, including the optional refinement.
    for a,b in sorted(H.forced):
        if a>b:
            continue
        has_link = b in H.singles[a]
        both_forced = len(H.forced[a,b])==len(H.forced[b,a])==4
        peer = (a,b) in H.peer or (b,a) in H.peer
        if peer:
            if (a,b) not in H.peer:
                a,b = b,a
            linked = H.peer[a,b]
            assert not has_link and not both_forced
            assert p[a]+p[b]<=2*(50900 if linked else 76700)*10**10
            assert H.third_forced[a,b]
            threshold = 240*10**12
            if linked:
                edge, = [o if x==b else t for x,y,o,t,e in H.kept if b in (x,y)]
                from linkcheck import demand,extra as inc
                row=tuple(min(H.d[z],6)-2 for z in edge)
                assert (demand(row)+sum(inc[i] for i in row)+max(inc)*(2-row.count(0)))*scale<=380*10**12
                threshold+=380*10**12
                if any(H.d[z]==2 for z in H.people[a]):
                    assert max(H.d[z] for z in H.people[a])>=3
                    threshold-=47*10**12
                else:
                    assert min(H.d[z] for z in H.forced[a,b])>=3
        else:
            f = H.special_count[a]
            price = H.special_price[a]
            assert f==H.special_count[b] and (f in (2,4))==has_link
            if has_link:
                e = H.singles[a][b]
                short = any(H.d[z]==2 for z in H.people[e])
                k = len(H.third_forced[a,b])+len(H.third_forced[b,a])
                if a in H.advanced:
                    from payments import increments
                    j,b4,ell = H.advanced[a]
                    bonus= increments[j][b4][ell]
                    assert f==4 and k==2 and price==(536+44*j+bonus)*10**12
                    threshold,maxsum = (1196+44*j+bonus)*10**12,35824-1500*(j+b4)
                elif short:
                    assert f==2
                    threshold,maxsum = (900+80*k)*10**12,50900-2500*k
                else:
                    threshold,maxsum = (1000+80*k)*10**12,45824-2500*k
                Z = L_upper(4*h[2],scale)-2*h[1]-4*h[2]
                members=H.people[e]
                higher=sum(H.d[z]>=4 for z in members)
                steps=int(higher==2) if short else max(0,higher-2) if f==4 else 0
                if steps:
                    assert all(sum(H.d[z]>=4 for z in members & H.people[x])>=steps
                               for x in (a,b))
                    threshold += (200 if short else 350)*10**11*steps
                    maxsum -= 3000*steps
                    stats['higher isolated link payments'] += 1
                due = sum(Z if H.d[z]==2 else
                          (1475 if H.d[z]==3 else 1825)*10**11
                          for z in members)
                assert due+price<=threshold
            else:
                threshold = (1200 if both_forced else 800)*10**12
                maxsum = 55976
            assert p[a]+p[b]<=2*maxsum*10**10
        gap = 0
        witnesses = []
        attached = []
        parts={}
        for v in (a,b):
            previous_part=gap
            q = loss(up[v])
            gap += 4*L_lower(p[v],scale)-2*q
            witnesses.append(upper(p[v])+upper(q))
            if v in extra:
                e,u,discount = extra[v]
                assert down[e]==(1<<v)|(1<<e)
                twice_v = loss(up[e])-2*L_lower(u,scale)+discount
                gap -= max(0,twice_v)
                witnesses.append(upper(loss(down[e]))+upper(loss(up[e])))
                witnesses.append(upper(q)+upper(p[v]+discount+loss(up[e]))
                                 +upper(p[v]+u))
                attached.append((e,u,discount))
            parts[v]=gap-previous_part
        if peer:
            gap=parts[a]+((11 if linked else 8)*parts[b])//16
        assert len(attached)<=(2 if peer else 1)
        if len(attached)==2:
            stats['peer pairs with two exceptional reductions'] += 1
        for x,y in ((a,b),(b,a)):
            inc = p[x]+p[y]
            spend = sum(h[1]-h[H.d[z]] for z in H.forced[x,y])
            spend += sum(h[2]-h[H.d[z]] for z in H.third_forced[x,y])
            omit = upper(loss(up[x]))+upper(p[x]+spend+loss(up[y]))
            witnesses.append(omit+upper(inc))
            for ordering in permutations(attached):
                omitted,previous,mask = omit,inc,(1<<x)|(1<<y)
                for e,u,discount in ordering:
                    assert loss(up[e]|mask)>=loss(up[e])+previous+discount
                    omitted += upper(previous+discount+loss(up[e]))
                    previous += u
                    mask |= 1<<e
                    witnesses.append(omitted+upper(previous))
        if gap>threshold:
            stats['special pairs funded by the reduced gaps'] += 1
        else:
            assert min(witnesses)<=UNIT
            stats['special pairs with a successful test'] += 1
    J.cache_clear()
    loss.cache_clear()
    return total


@lru_cache(None)
def log_upper(a,b):
    """Upper bound times UNIT on log(a/b), for 1 <= a/b <= 2."""
    assert b <= a <= 2*b
    # For x=(a-b)/(a+b)<=1/3 use 2*sum x^j/j over odd j, rounding up.
    # The tail from j=51 is at most 2*x^51/(51*(1-x^2)) <= 3*x^51/51.
    p,q = a-b,a+b
    y = (UNIT*p+q-1)//q
    value = 0
    for j in range(1,51,2):
        value += (2*y+j-1)//j
        y = (y*p*p+q*q-1)//(q*q)
    return value + (3*y+50)//51


@lru_cache(None)
def L_upper(twice_x,scale):
    """Upper bound on scale*L(x) for x=twice_x/(2*scale)."""
    # log(a/(a-1)) decreases with a>1. Substitute a lower bound on exp(x).
    a = exp_lower(twice_x,scale)
    b = a-UNIT
    assert b>0
    val = 0
    while a>2*b:
        b *= 2
        val += log_upper(2,1)
    return ((val+log_upper(a,b))*scale+UNIT-1)//UNIT


seen_five,seen_six = set(),set()


def previous_kind(A,z,i):
    """Role immediately before change i, using only earlier events."""
    if i==1:
        return '-'
    f = A.line[z][1]
    if A.s[f]!=2:
        if A.s[f]>=4:
            return 'O'
        return 'T' if len(A.new[f])==3 else 'C'
    if i==2:
        return 'A'
    second = A.s[A.line[z][2]]
    if second!=4:
        return 'P' if second==3 else 'S'
    if i==3:
        return 'F'
    return 'D' if A.s[A.line[z][3]]==4 else 'L'


def transfer_key(A,z,i):
    # Reconstruct the still-unmet labels and their first arrival times
    # directly, independently of the multiset update in check_accounts.
    arrival = {}
    for j,e in enumerate(A.line[z][1:i],1):
        for x in A.S[e]:
            arrival.setdefault(x,j)
    met = {A.label[p] for p in A.partner[z][:i]}
    waiting = tuple(sorted(v for x,v in arrival.items() if x not in met))
    return previous_kind(A,z,i),i,waiting,A.arr[z][i]


def four_A(H,T,keys):
    """Two five-label payments with four second changes from initial swaps."""
    if sum(q=='A' for q,i,w,u in keys)!=4:
        return 0
    peer = any(q=='C' and u==1 for q,i,w,u in keys)
    common = (not peer and sum(q=='C' and i==2 for q,i,w,u in keys)==2
              and not any(q=='S' and i==4 for q,i,w,u in keys))
    if not (peer or common):
        return 0
    pair = {a for a in H.initial if H.S[a]<=T}
    assert len(pair)==2
    C, = [e for e in H.events if H.s[e]==3 and H.S[e]<=T]
    a, = pair & H.past[C]
    b, = pair - {a}
    assert H.past[C]=={a,C} and len(H.new[C])==1
    assert {e for e in H.events if H.S[e]<T}=={a,b,C}
    assert H.people[b].isdisjoint(H.people[a]|H.people[C])
    children = H.people[C]-H.people[a]
    assert len(children)==2 and children<=H.child.keys()

    def next_at_T(z,e):
        j = H.idx[z][e]+1
        return j<=H.d[z] and H.S[H.line[z][j]]==T

    if common:
        assert b not in H.common and b not in H.coupon
        assert C not in H.common_events
        H.common_events.add(C)
        assert all(next_at_T(z,b) for z in H.people[b])
        assert all(next_at_T(z,C) for z in H.people[C])
        assert not any(b in (x,y) for x,y,*_ in H.links)
        assert not H.people[b].intersection(H.parent)
        assert H.future[b]-{b}==H.future[C]-{C}
        k = sum(q=='S' and i==3 for q,i,w,u in keys)
        assert k==sum(H.d[z]>=3 and H.S[H.line[z][3]]==T for z in H.people[b])
        j3=sum(q=='C' and i==3 for q,i,w,u in keys)
        assert j3==sum(H.d[z]>=3 and H.S[H.line[z][3]]==T for z in children)
        H.common[b] = a,C,k,j3
        stats['common strict futures with '+str(k)+' third changes'] += 1
        return (300,360,428)[j3]*10**12

    assert H.coupon.isdisjoint(pair) and not any(a in (x,y) for x,y,*_ in H.links)
    assert not any(H.line[o[0]][1] in pair for e,outs in H.assign.items()
                   if len(H.new[e])==1 for o in outs)
    assert (a,b) not in H.peer
    links = [e for x,y,o,t,e in H.kept if b in (x,y)]
    assert len(links)<=1
    linked = bool(links)
    H.peer[a,b] = linked
    H.third_forced[a,b]=tuple(z for z in H.people[a]&H.people[C]
                  if H.d[z]>=3 and H.S[H.line[z][3]]==T)
    assert H.third_forced[a,b]
    H.peeruses[a] += 2
    H.peeruses[b] += 2 if linked else 1
    for x,y in ((a,b),(b,a)):
        output, = [o for o in H.out[x] if next_at_T(o[0],x)]
        assert next_at_T(output[1],x) and H.line[output[0]][2] in H.future[y]
        assert (x,y) not in H.forced
        H.forced[x,y] = output
    assert set(H.forced[a,b])==H.people[a]-H.people[C]
    assert any(H.partner[z][i] in H.forced[a,b] and H.arr[z][i]==1
               for z in children for i in range(2,H.d[z]+1) if H.S[H.line[z][i]]==T)
    if linked:
        assert all(H.d[z]>=2 for z in H.people[b])
        assert len(H.singles[b])==1
        stats['peer payments at a linked swap'] += 1
    else:
        stats['peer payments without a remaining link'] += 1
    return 240*10**12


def special_set(H,T,keys):
    """Record the payment and both possible orders for a five-label bonus."""
    if sorted(q for q,i,w,u in keys)==list("CFFP"):
        pair={a for a in H.initial if H.S[a]<=T}
        assert len(pair)==2
        C,=[e for e in H.events if H.s[e]==3 and H.S[e]<=T]
        a,=pair&H.past[C]
        b,=pair-{a}
        e=H.singles[a][b]
        assert len(H.singles[a])==1 and e not in H.stopped|H.direct
        T_event,=[e for e in H.events if H.S[e]==T]
        parent,=H.people[a]&H.people[C]&H.people[T_event]
        assert H.line[parent][3]==T_event and T_event in H.future[b]
        assert a not in H.cffp
        H.cffp[a]=b,C,e,parent
        H.bonus+=H.cffp_cost
        return H.cffp_cost
    counts = Counter(key[0] for key in keys)
    a,f = counts['A'],counts['F']
    has = counts['C']+counts['P']>0
    if a==8 or (a==6 and has):
        price = (1200 if a==8 else 800)*10**12
    elif a==2 and f in (2,4) and has:
        parent_steps = sum(q=='P' and i==3 for q,i,w,u in keys)
        price = ((240 if f==2 else 340)+80*parent_steps)*10**12
        advanced = (f==4 and parent_steps==2 and sum(q=='S' and i==3 for q,i,w,u in keys)==2)
        if advanced:
            fourth = sum(q=='P' and i==4 for q,i,w,u in keys)
            def copies(kind):return sum(q==kind and i==4 for q,i,w,u in keys)
            from payments import increments
            b4,ell=copies('S'),max(0,copies('L')-2)
            price = (536+44*fourth+increments[fourth][b4][ell])*10**12
    else:
        price = four_A(H,T,keys)
        H.bonus += price
        return price
    pair = {x for x in H.initial if H.S[x]<=T}
    assert len(pair)==2 and H.special.isdisjoint(pair) and H.coupon.isdisjoint(pair)
    H.special.update(pair)
    for x in pair:
        H.special_count[x] = f
        H.special_price[x] = price
    matched = [(x,y,o,q,e) for x,y,o,q,e in H.links if x in pair or y in pair]
    assert not any(H.line[o[0]][1] in pair for rows in H.assign.values() for o in rows)
    if a==2:
        assert f in (2,4) and len(matched)==1
        x,y,left,right,e = matched[0]
        assert {x,y}==pair and (x,y) not in H.double and H.s[e]==4
        assert e not in H.stopped|H.direct
        for o in (left,right):
            assert sum(H.d[z]>=3 and H.S[H.line[z][3]]==T for z in o)==f//2
        for v,w in ((x,y),(y,x)):
            parents = tuple(z for z in H.people[v] if z in H.parent and H.d[z]>=3
                            and H.S[H.line[z][3]]==T)
            assert all(H.line[z][3] in H.future[w] for z in parents)
            H.third_forced[v,w] = parents
        parents = H.third_forced[x,y]+H.third_forced[y,x]
        assert len(parents)==parent_steps<=2
        stats[str(f)+'-F sets with '+str(parent_steps)+' third changes on parents'] += 1
        if advanced:
            assert min(H.d[z] for z in H.people[x]|H.people[y])>=3
            assert fourth==sum(H.d[z]>=4 and H.S[H.line[z][4]]==T for z in parents)
            assert copies('L')==sum(H.d[z]>=4 and H.S[H.line[z][4]]==T for z in left+right)
            rest=(H.people[x]|H.people[y])-set(left+right)-set(parents)
            assert copies('S')==sum(H.d[z]>=4 and H.S[H.line[z][4]]==T for z in rest)
            H.advanced[x] = H.advanced[y] = fourth,b4,ell
            stats['improved four-F sets with '+str(fourth)+' fourth changes on parents'] += 1
        if f==2:
            k = sum(H.d[z]==2 for z in left+right)
            assert k in (0,2)
            stats['special two-F sets with '+str(k)+' linked degree-two people'] += 1
    else:
        assert f==0 and not matched
    other = {}
    for x,y in permutations(sorted(pair)):
        forced = []
        second = []
        for o in H.out[x]:
            u,v = o
            assert H.d[u]>=2 and H.line[u][2]==H.line[v][2]
            e = H.line[u][2]
            assert H.s[e] in (3,4,5)
            second.append(H.s[e])
            if H.s[e]==3:
                assert all(z in H.parent for z in o)
            else:
                assert H.S[e]==T or (H.s[e]==4 and f in (2,4))
                assert e in H.future[y]
                forced += list(o)
        other[x] = tuple(sorted(second))
        H.forced[x,y] = tuple(forced)
    target = {8:[(5,5),(5,5)], 6:[(3,5),(5,5)], 2:[(3,4),(4,5)]}
    assert sorted(other.values())==target[a]
    H.bonus += price
    stats['special five-label sets with '+str(a)+' A and '+str(f)+' F keys'] += 1
    return price


def test_transfers(H):
    """Check the exact restrictions, keys and sums at supports five and six."""
    from account import five,six
    H.common,H.common_events = {},set()
    H.peer,H.peeruses = {},Counter()
    H.cffp = {}
    H.cffp_cost = 60*10**12
    H.bonus = 0
    H.special,H.special_count,H.forced,H.keys = set(),{},{},{}
    H.special_price = {}
    H.third_forced = defaultdict(tuple)
    H.advanced,H.dkeys = {},set()
    for size,table,seen in ((5,five,seen_five),(6,six,seen_six)):
        balances,counts = Counter(),defaultdict(list)
        for e in H.events:
            if H.s[e]!=size:
                continue
            T = frozenset(H.S[e])
            for z in H.people[e]:
                i = H.idx[z][e]
                key = transfer_key(H,z,i)
                assert key in table and (z,i) not in H.keys
                seen.add(key)
                H.keys[z,i] = key
                balances[T] += table[key]
                counts[T].append(key)
                stats['adjustments at support '+str(size)] += 1
        for T,total in balances.items():
            from earn import fee
            limit = special_set(H,T,counts[T]) if size==5 else fee(counts[T])*10**12
            if size==6:H.bonus+=limit
            if (size==5 and any(q=='O' for q,i,w,u in counts[T]) and
                    any(q in ('P','C') for q,i,w,u in counts[T])):
                recipients = [z for z in H.vertices if H.d[z]>=4 and H.S[H.line[z][4]]==T
                              and previous_kind(H,z,4)=='D']
                assert len(recipients)==sum(q=='D' for q,i,w,u in counts[T])
                for z in recipients:
                    assert z not in H.dkeys and H.d[z]>=4
                    H.dkeys.add(z)
                    a = H.line[z][1]
                    assert {v for v in H.initial if H.S[v]<=T}=={a}
                    assert len(H.people[a].intersection(H.parent))==2
                    event, = [f for f,outs in H.assign.items() if any(z in o for o in outs)]
                    assert len(H.assign[event])==1 and H.S[event]<=T
                    assert len(H.new[event]) in (1,2)
                    stats['D payments from groups of '+str(len(H.new[event]))] += 1
                limit += len(recipients)*400*10**11
            assert total<=limit
            # The events with support contained in T form an ideal.
            # Replay it with both sexes renumbered by the original couples.
            names = {x:j for j,x in enumerate(sorted(T))}
            events = [e for e in H.events if H.S[e]<=T]
            kept = set(events)
            assert all(H.past[e]<=kept for e in events)
            word = tuple(tuple(names[x] for x in H.word[e]) for e in events)
            P = History(size,word,range(size,2*size))
            check = 0
            for j,e in enumerate(events):
                assert P.S[j]=={names[x] for x in H.S[e]}
                if P.s[j]!=size:
                    continue
                for z in H.people[e]:
                    w = names[H.label[z]] + (size if z>=H.n else 0)
                    i = H.idx[z][e]
                    assert w in P.people[j] and P.idx[w][j]==i
                    key = transfer_key(P,w,i)
                    assert key==H.keys[z,i]
                    check += table[key]
            assert check==total
        stats['sets balanced and replayed at support '+str(size)] += len(balances)


    assert set(H.common).isdisjoint(H.special|set(H.peeruses))
    assert H.special.isdisjoint(H.peeruses)
    assert set(H.cffp).isdisjoint(H.special|set(H.peeruses)|H.coupon)
    assert not H.common_events.intersection(C for b,C,e,r in H.cffp.values())
    assert all(uses<=2 for uses in H.peeruses.values())
    assert len(H.forced)==len(H.special)+2*len(H.peer)
    stats['two peer claims sharing one swap'] += sum(
        sum(q==b for _,q in H.peer)==2 for b in H.peeruses)


def allowance(d):
    """Amount per recipient on assignments and on non-stopping double links."""
    assert d>=2
    return (20244 if d<=3 else 24800 if d==4 else 26400 if d==5 else 27300)*10**10


def double_due(H,z,Z):
    d=H.d[z]
    if d==2:return Z
    if H.s[H.line[z][3]]==4:return allowance(d)
    return (1475 if d==3 else 1705 if d==4 else 1805 if d==5 else 1825)*10**11


def test_top(H):
    """Call after check_links(H). Amounts are in units of 1/100000."""
    degree = Counter(q for a, b, *_ in H.kept for q in (a,b))
    owner, donors, paid = {}, Counter(), set()
    for f, outputs in H.assign.items():
        for output in outputs:
            for z in output:
                assert z not in owner
                owner[z] = ('assigned', f)
    for a,b,A,B,_ in H.links:
        how = ('double' if (a,b) in H.double else
               'leaf' if min(degree[a],degree[b]) == 1 else 'internal')
        for z in A+B:
            assert z not in owner
            owner[z] = (how,(a,b))
    for z in H.vertices:
        if H.d[z] < 3 or H.line[z][1] not in H.initial:
            continue
        f, g = H.line[z][2:4]
        if (H.s[f],H.s[g]) != (4,5):
            continue
        how, key = owner[z]
        assert z not in paid
        paid.add(z)
        due = (14750 if H.d[z]==3 else 17050 if H.d[z]==4 else 18050 if H.d[z]==5 else 18250)
        if how=='double':
            assert due*10**10==double_due(H,z,0)
        elif how=='assigned':
            assert due*10**10 <= allowance(H.d[z])
        else:
            a,b = key
            assert H.S[f] == H.S[a] | H.S[b]
            x, = H.S[g] - H.S[f]
            e = H.line[x][1]
            assert e in H.past[g] and H.new[e] == {x}
            assert H.s[e] in (3,5)
            if H.s[e] == 3:
                assert how == 'leaf'
            if how == 'leaf':
                assert degree[a] == 1 or degree[b] == 1
            else:
                assert degree[a] == degree[b] == 2
                assert H.s[e] == 5 and H.initial & H.past[e] == {a,b}
                assert sum((u,v)==key for u,v,*_ in H.links) == 1
                donors[e] += 1000
        stats['support-five extra payment, '+how] += 1
    assert all(t <= 2*2000 for t in donors.values())


@lru_cache(None)
def exp_upper(twice_x,scale):
    """Upper bound times UNIT on exp(twice_x/(2*scale))."""
    assert 0 < twice_x <= 64*scale
    # At x<=32 the exponential tail starting at term 128 is at most
    # twice this term. Round up in Horner's rule.
    a = 2*UNIT
    for j in range(128,0,-1):
        m = 2*scale*j
        a = UNIT+(a*twice_x+m-1)//m
    return a


@lru_cache(None)
def L_lower(twice_x,scale):
    """Lower counterpart of L_upper for checking convexity savings."""
    a = exp_upper(twice_x,scale)
    b, shifts = a-UNIT, 0
    while a>2*b:
        b *= 2
        shifts += 1
    def log_down(u,v):
        p,q = u-v,u+v
        y,total = UNIT*p//q,0
        for j in range(1,51,2):
            total += 2*y//j
            y = y*p*p//(q*q)
        return total
    return (log_down(a,b)+shifts*log_down(2,1))*scale//UNIT


def check_accounts(A,B,h,scale):
    """Check actual lines, both sets of reverse claims, and the combined charges."""
    from account import (K,D,h as table,g,b,H,G,mu,nu,V,top,big,phi,R,
                         credit,need,boost,E,X,role,five,six,large,ZMAX)
    fee=2*top
    assert scale==10**15 and table[:len(h)]==h and 2*top<=V and top==1000*10**10
    W = list(accumulate(h))
    # Each linked degree-two cost L(2h_2) and its matching term in
    # Z cancel exactly. Use the very same integer on both sides below.
    Z = L_upper(4*h[2],scale)-2*h[1]-4*h[2]
    assert Z<=15746*10**10

    import rank
    from account import debit

    def fund(A,RH):
        def loss(events):
            return sum(W[A.d[z]]-W[A.d[z]-sum(e in events for e in A.line[z][1:])]
                       for z in A.vertices)
        p = {e:loss(A.past[e]) for e in A.events if A.new[e]}
        rhs = sum(len(A.new[e])*loss(A.future[e]) for e in p)
        assert rhs==sum(A.s[e]*h[i] for row in A.line for i,e in enumerate(row[1:],1))
        cash,saved,draw = ([0]*len(A.vertices) for _ in range(3))
        grants = set()
        pool = Counter()

        # Locate the precise parent ranks for which extra reverse-line
        # deposits can be used, and check the two endpoints together.
        paired = {}
        for v,x in RH.parent.items():
            d,t = RH.d[v],RH.d[x]
            if not rank.eligible(t,d):
                continue
            c = RH.line[x][1]
            if not all(RH.d[w]>=2 for w in RH.people[c] if RH.idx[w][c]==1):
                continue
            assert A.line[v][d-1]==A.line[x][t] and A.line[v][d-2]==A.line[x][t-1]
            s = A.s[A.line[x][t]]
            previous = A.s[A.line[x][t-1]]
            assert s>=d and previous>=d-1>K and RH.line[v][1] in RH.initial
            assert v not in paired and x not in paired
            if s<d+rank.SPREAD:
                paired[v] = rank.parent(d,s,previous)
                uc,ua=A.arr[v][d-1:d+1]
                if previous==d-1:
                    assert uc==d-1 and ua>=d-1
                    stats['saturated reverse parents'] += 1
                if previous==d:
                    assert max(uc,ua)>=d-1
                    if s>d:
                        stats['one unseen before two changes, early arrival forced' if uc==d-1
                              else 'one unseen before two changes, late arrival forced'] += 1
                if s==d:
                    assert ua==d
                stats['paired reverse parents'] += 1
            else:
                stats['paired supports beyond the finite range'] += 1

        def saving(z,e):
            d = A.d[z]
            if z in paired:
                i=A.idx[z][e]
                u=A.arr[z][i]
                s=A.s[A.line[z][d-1]]
                p=A.s[A.line[z][d-2]]
                w=A.s[e]
                if p<=d and i==d-1 and u==d-1:
                    return rank.discount(d,s)
                m=d if s==d else d-1
                if p<=d and d<=D and i==d and u>=m and w<2*m:
                    return rank.forced(d,w,u)
            return 0

        # Check transfers at each partnership. The small and large
        # support inequalities are disjoint.
        for e,pairs in enumerate(A.out):
            s = A.s[e]
            for x,w in pairs:
                u,v = A.arr[x][A.idx[x][e]],A.arr[w][A.idx[w][e]]
                if 5<=s<=K:
                    assert phi[s,u]+phi[s,v]<=0
                if s>K:
                    assert (G[u-1]+G[v-1]+saving(x,e)+saving(w,e)
                            <=debit(A.idx[x][e],s)+debit(A.idx[w][e],s))

        for z in A.vertices:
            t = A.d[z]
            if t==0:
                continue
            f = A.line[z][1]
            sizes = [1]+[A.s[e] for e in A.line[z][1:]]
            if f in A.initial:
                kind = ('A' if t==1 else 'P' if sizes[2]==3 else 'S' if sizes[2]>=5
                        else 'F' if t==2 else 'D' if sizes[3]==4 else 'L5' if sizes[3]==5 else 'L')
            else:
                kind = 'O' if sizes[1]>=4 else 'C' if z in A.child else 'T'
            assert (kind=='P')==(z in A.parent) and (kind=='C')==(z in A.child)
            assert kind!='T' or len(A.new[f])==3
            target = need(kind,t)
            if kind=='F':
                assert target==0
            if kind=='D':
                assert target==role('I',t)-allowance(t)
            required_top = top if kind=='L5' else 0
            if kind=='T' and t>=2:
                assert target==role('O',t)-120*10**12
                stats['initial triple discounts'] += 1
            # Reconstruct the state and the available amount along the
            # small prefix. Include the first large-support payment once.
            waiting, balance, exited = [],0,False
            # Twice the actual line income.  Every addition beyond the raw
            # support sum has a matching charge on another line or event.
            wealth = 0
            y_cap = min(sizes[t],sizes[t-1]+1)
            if t<=K:
                saved[z] = credit(t,y_cap)
            for i,e in enumerate(A.line[z][1:],1):
                s,u = sizes[i],A.arr[z][i]
                wealth += 2*s*h[i]
                if not exited:
                    previous = i+len(waiting)
                    assert previous==sizes[i-1]<=s
                    if kind=='C' and i==2 and s==4:
                        assert z in A.grants and z not in grants
                        grants.add(z)
                        balance += V
                        wealth += 2*V
                        stats['child donor payments'] += 1
                        stats['payments to degree-two children'] += int(t==2)
                        stats['payments with third support four'] += int(t>=3 and sizes[3]==4)
                    if i==3:
                        balance += required_top
                if s<=K:
                    assert not exited
                    if s in (5,6):
                        table_at_s = five if s==5 else six
                        key = previous_kind(A,z,i),i,tuple(waiting),u
                        assert key==A.keys[z,i] and key in table_at_s
                        balance += table_at_s[key]
                        wealth += 2*table_at_s[key]
                    waiting += [i]*(s-previous)
                    waiting.remove(u)
                    assert len(waiting)+i+1==s
                    if s>=5:
                        wealth += 2*phi[s,u]
                        balance += ((s-max(4,i+1))*(h[i]-g[i])+G[i-1]-G[u-1]
                                    -b[i]+phi[s,u])
                    stats['small support transitions'] += 1
                else:
                    # Compare twice the amount, avoiding half-unit rounding.
                    Q = 2*debit(i,s)
                    wealth += 2*G[u-1]-Q+2*saving(z,e)
                    if not exited:
                        assert i<=K and len(waiting)==previous-i
                        exited = True
                        stats['exits from small supports'] += 1
                        if t<=K:
                            # The skipped entries are the most expensive
                            # arrivals that could still be matched. Verify
                            # against the actual never-met labels.
                            refund = sum(G[i-1]-G[v-1] for v in waiting[t-i+1:])
                            met = {A.label[w] for w in A.partner[z]}
                            actual = sum(g[j]*len(A.S[A.line[z][j]]-met)
                                         for j in range(1,i))
                            assert 0<=refund<=actual
                            balance += refund
                            stats['prefix refunds before large supports'] += int(refund>0)
                            if t==i:
                                assert y_cap==previous+1
                                stats['last-step exits on short lines'] += 1
                            else:
                                stats['earlier exits on short lines'] += 1
                        else:
                            assert balance+sum(big[i:K])>=target
                            stats['exits on long lines'] += 1
                    if t<=K:
                        # No R or ordinary degree envelope is drawn here.
                        y = (min(y_cap,ZMAX) if i==t else min(y_cap,ZMAX)-1
                             if i==t-1 else 0)
                        if i>=t-1 and sizes[t-1]>K:
                            y = min(s,ZMAX)
                        lower = large(i,t,y)
                        amount = (s-max(4,i+1))*h[i]+G[i-1]-b[i]
                        amount -= g[i]*(t+1-max(4,i+1))
                        assert s>=y and 2*amount-Q>=2*lower
                        balance += lower
                    else:
                        amount = (s-max(4,i+1))*(h[i]-g[i])+G[i-1]-b[i]-R(i,s)
                        assert 2*amount-Q>=2*big[i]
                        balance += big[i]
                        if K<=i<=t<=D:
                            assert 2*X(i,s)==2*(amount-big[i])-Q
                            assert X(i,s)+g[i]*max(0,s-t-1)>=E(i,t,0)
                            stats['degree envelope occurrences'] += 1
            if not exited:
                s = sizes[t]
                assert t<K and sizes[t-1]==s-waiting.count(t)-(A.arr[z][t]==t)
                refund = sum(G[t]-G[v-1] for v in waiting)
                met = {A.label[w] for w in A.partner[z]}
                assert refund==sum(g[j]*len(A.S[A.line[z][j]]-met) for j in range(1,t+1))
                balance += refund
                stats['small support endings'] += 1
            if t<=K:
                assert balance>=target+saved[z]
                if sizes[t-1]>K:
                    saved[z] = balance-target
                stats['short lines saving a positive reverse credit'] += int(saved[z]>0)
            else:
                assert exited and balance>=target
                # For longer lines reserve on the two actual final
                # supports. The degree bonus is already in H.
                for i,rate in ((t,mu[t]),(t-1,nu[t])):
                    assert rate==g[i]
                    s = sizes[i]
                    available = rate*max(0,s-t-1)
                    if t<=D:
                        available += X(i,s)-E(i,t,0)
                        assert available>=E(i,t,s)-E(i,t,0)>=0
                    saved[z] += R(i,s)+available
                assert saved[z]>=credit(t,y_cap)
                if z in paired:
                    s = sizes[t-1]
                    extra = rank.extra(t-1,t,s)+saving(z,A.line[z][t-1])
                    if t<=D:
                        if sizes[t-2]<=t and A.arr[z][t]>=(t if s==t else t-1):
                            value=rank.extra(t,t,sizes[t])+saving(z,A.line[z][t])
                            assert value>=rank.terminal(t,s)
                            stats['parents using the final reverse change']+=1
                            extra+=value
                        extra += sum(rank.extra(i,t,sizes[i])
                                     for i in range(max(K,t-1-rank.WIDE),t-1))
                    assert extra>=paired[z]
                    # The parent has no ordinary claim, so replace the
                    # default reserve by this calculation.
                    saved[z] = paired[z]
            assert H[t]==sum((i+1)*h[i]+b[i] for i in range(1,t+1))+boost(t)
            cash[z] = H[t]+min(sizes[1]-2,2)*h[1]+target-required_top
            if t>=2 and sizes[2]>=4:
                cash[z] += h[2]
            if kind=='O':
                cash[z] -= fee
                if sizes[1]==5:
                    pool[f] += fee

            assert 2*(cash[z]+saved[z]+fee*(kind=='O'))<=wealth
            if t>=2 and (kind=='C' or (kind=='O' and len(A.new[f])==1)):
                old = A.partner[z][1]
                j = A.idx[old][f]
                y = A.d[old]-j+2
                assert RH.s[RH.line[z][t]]>=y and RH.s[RH.line[z][t-1]]>=y-1
                if t==2 and y>=5:
                    assert RH.s[RH.line[z][1]]>=4 and RH.partner[z][1]==old
                    assert RH.d[old]-RH.idx[old][RH.line[z][1]]+2==j+2
                    stats['degree-two reverse claims with y at least five'] += 1
                if K<t<=D and y>t+1:
                    stats['reverse draws using degree envelopes'] += 1
                if t<=K and y>ZMAX:
                    assert credit(t,y)==credit(t,ZMAX)
                    stats['reverse claims past the credit cap'] += 1
                draw[z] = credit(t,y)
                assert draw[z]>=0
                stats['reverse draws'] += 1
        assert grants==A.grants
        # Grants at second support four are covered by either a
        # one-stop reserve or the signed differences of the charge tests.
        assert (sum(cash)+sum(saved)+sum(pool.values())<=
                rhs+A.cross_claims*V+A.bonus+400*10**11*len(A.dkeys))
        return loss,p,rhs,cash,saved,draw,pool

    def direction(A,RH,funds,reverse):
        loss,p,rhs,cash,saved,draw,pool = funds
        opposite = reverse[4]
        for v,x in A.parent.items():
            d,t = A.d[v],A.d[x]
            if not rank.eligible(t,d):
                continue
            c = A.line[x][1]
            if not all(A.d[w]>=2 for w in A.people[c] if A.idx[w][c]==1):
                continue
            assert draw[v]==0 and draw[x]==credit(t,d)
            s = RH.s[RH.line[x][t]]
            previous = RH.s[RH.line[x][t-1]]
            if s<d+rank.SPREAD:
                draw[v] = rank.parent(d,s,previous)
            if t<=K:
                # The actual short-prefix residual was computed in fund().
                draw[x] = opposite[x]
            else:
                p0 = d-1 if s>=d+rank.SPREAD else previous
                draw[x] = rank.child(t,min(s,d+rank.SPREAD),p0)
            assert draw[x]<=opposite[x] and draw[v]<=opposite[v]
            stats['paired reverse draws'] += 1
            stats['paired reverse draws on long child lines'] += int(t>K)

        # Assignments consume one payment from each of two distinct
        # people, or use the discount on the assigned singleton below.
        assigned, debit = {}, {}
        recipients = set()
        for f,outputs in A.assign.items():
            assert len(A.new[f]) in (1,2)
            for x,out in zip(sorted(A.new[f]),outputs):
                for giver,z in zip((x,A.partner[x][0]),out):
                    assert giver not in debit and z not in recipients
                    recipients.add(z)
                    amount = allowance(A.d[z])
                    assert amount<=h[1]-h[A.d[z]]
                    if len(A.new[f])==2:
                        assert amount<=2*h[1]+h[2]-560*10**12
                    debit[giver] = amount
                    cash[z] += amount
                    cash[giver] -= amount
                    if z in A.dkeys:
                        # Already included once through the support-five
                        # transfer. Charge only its source here.
                        inc = 400*10**11
                        assert len(outputs)==1
                        if len(A.new[f])==1:
                            assert amount+inc<=h[1]-h[A.d[z]]
                            debit[giver] += inc
                            cash[giver] -= inc
                        else:
                            spare, = A.new[f]-{x}
                            payer = spare if z<A.n else A.partner[spare][0]
                            assert payer not in debit
                            debit[payer] = inc
                            cash[payer] -= inc
                    stats['assignments to degree '+str(min(6,A.d[z]))+('+' if A.d[z]>=6 else '')] += 1
                if len(A.new[f])==1:
                    assert f not in assigned
                    assigned[f] = out
        degree = Counter(v for a,c,*_ in A.kept for v in (a,c))
        net = A.bonus
        remaining = defaultdict(list)
        for a,c,left,right,e in A.links:
            doubled = (a,c) in A.double
            leaf = min(degree[a],degree[c])==1
            if not doubled and e not in A.stopped|A.direct:
                for j,o in ((a,left),(c,right)):
                    remaining[j].append(o)
            for z in left+right:
                t = A.d[z]
                if doubled:
                    amount = double_due(A,z,Z)
                    stats['double links, degree '+str(min(6,t))+('+' if t>=6 else '')] += 1
                else:
                    amount = Z if t==2 else (140 if t==3 else 163 if t==4 else
                                              173 if t==5 else 180)*10**12
                    if t>=3:
                        third = A.line[z][3]
                        if leaf:
                            inc = (75 if t<=5 else 25)*10**11
                            amount += inc
                            assert amount<=1825*10**11
                            if A.s[third]==5:
                                assert amount==(1475 if t==3 else 1705 if t==4 else
                                                1805 if t==5 else 1825)*10**11
                            stats['leaf link increments'] += int(inc>0)
                        elif A.s[third]==5:
                            y, = A.S[third]-A.S[A.line[z][2]]
                            event = A.line[y][1]
                            pool[event] -= top
                            assert pool[event]>=0
                            cash[z] += top
                net += amount
                cash[z] += amount
        # Recover the opposite gap at a stopped link. When such a
        # link has a terminal neighbor, a direct split is sufficient.
        assert len(A.stopped)==len(RH.coupon)
        charged = 0
        paid = set()
        for a in A.initial:
            ds = [A.d[z] for z in A.people[a]]
            terminal = a in degree and 1 in ds
            doubled = any(a in edge for edge in A.double)
            if terminal:
                gap = 320*10**12
            elif doubled:
                gap = max(0,sum(L_lower(4*h[d],scale) for d in ds)-4*L_upper(p[a],scale))
            elif remaining[a]:
                from linkcheck import J as jensen
                row = sorted(min(6,A.d[z])-2 for o in remaining[a] for z in o)
                assert len(row) in (2,4)
                gap = sum(jensen(row[i],row[-1-i])*scale for i in range(len(row)//2))
                assert gap==int(gap)
                gap = int(gap)
                if a in A.cffp:
                    gap=cffp_jensen(A,a,scale)
                stats['degree-dependent link savings'] += int(gap>0)
            else:
                gap = 0
            if any(x==a and linked for (x,y),linked in A.peer.items()) and 2 in ds:
                assert max(ds)>=3 and not remaining[a] and not gap
                gap = 47*10**12
                stats['extra savings for a linked peer'] += 1
            if doubled:
                assert not terminal and a not in A.special
            if terminal:
                assert A.people[a].isdisjoint(A.parent)
            if a in A.special:
                # This pair pays from its own two gaps. Do not use the
                # mixed-output saving for these isolated components.
                assert not terminal and len(remaining[a])<=1
                gap = 0
            if a in A.coupon:
                assert a not in degree and gap==0 and ds==[2]*4
                assert loss(A.future[a])<=4*h[1]+8*h[2]
            # A reserve for two children may use the Jensen saving
            # on a parent output with exactly one stopped child.
            extra = 0
            for out in A.out[a]:
                e = A.line[out[0]][2] if A.d[out[0]]>=2 else None
                if A.stop_reserves.get(e)!=2:
                    continue
                assert not gap and not remaining[a] and not terminal
                assert all(v in A.parent for v in A.people[a])
                short,long = sorted(out,key=lambda z:A.d[z])
                assert A.d[short]==2 and A.d[long]>=3
                bonus = (47 if A.d[long]==3 else 97)*10**12
                assert (2*L_upper(2*(h[2]+h[A.d[long]]),scale)+bonus<=
                        L_lower(4*h[2],scale)+L_lower(4*h[A.d[long]],scale))
                extra += bonus
                cash[long] += bonus
                stats['mixed Jensen payments'] += 1
            if len({h[d] for d in ds})>1:
                assert 4*L_upper(p[a],scale)+gap+extra<=sum(L_lower(4*h[d],scale) for d in ds)
            else:
                assert not gap and p[a]==4*h[ds[0]]
            net -= gap
            # For initial swaps we charge the separate convexity bounds,
            # retaining the saving above and cancelling Z symbolically.
            separate = sum(L_upper(4*h[d],scale) for d in ds)
            charged += separate-gap-extra-4*Z*(a in A.coupon)
            for z in A.people[a]:
                assert z not in paid
                paid.add(z)
                cash[z] -= L_upper(4*h[A.d[z]],scale)
                if z not in A.parent:
                    assert cash[z]>=0
        initial_charge = charged
        for e in p:
            if e in A.initial:
                continue
            fresh = [z for z in A.people[e] if A.idx[z][e]==1]
            assert paid.isdisjoint(fresh)
            paid.update(fresh)
            count = len(A.new[e])
            cost = 2*count*L_upper(p[e],scale)
            if count>=2:
                for z in fresh:
                    assert L_upper(2*count*h[A.d[z]],scale)<=cash[z]
            elif A.s[e]==3:
                parents = [A.child[z] for z in fresh]
                a = A.line[parents[0]][1]
                if all(A.d[z]>=2 for z in fresh):
                    discount = 2*h[1]-sum(h[A.d[v]] for v in parents)
                    cost = 2*L_upper(p[e]-p[a],scale)-discount
                    for z,v in zip(fresh,parents):
                        sub = L_upper(2*(h[A.d[z]]+h[A.d[v]-1]),scale)-h[1]+h[A.d[v]]
                        from grants import grant
                        w=grant(A.d[z],A.d[v])
                        cash[z]+=w
                        net+=w
                        stats['exceptional payments by degree ratio'] += int(w>0)
                        assert sub<=cash[z]+draw[z]+cash[v]+draw[v]
                elif sum(A.d[z]==1 for z in fresh)==1:
                    # The continuing child has degree t. Its reverse
                    # credit may depend on its parent's degree.
                    child, = [z for z in fresh if A.d[z]>1]
                    if A.d[child]==2:
                        assert p[e]>=2*(h[1]+h[2])
                        if A.d[A.child[child]]<=4:
                            assert p[e]>=2*(h[1]+h[2]+h[4])
                            stats['mixed stops with short parent'] += 1
                        else:
                            assert draw[child]>=0
                            stats['mixed stops with longer parent'] += 1
                    else:
                        assert p[e]>=2*h[1]+h[2]
                    if a in A.cffp:
                        assert e==A.cffp[a][1] and not A.stop_reserves.get(e,0)
                        assert V>=A.cffp_cost and cost+A.cffp_cost<=sum(cash[z]+draw[z] for z in fresh+parents)
                    units = A.stop_reserves.get(e,0)
                    assert units in (0,1,2)
                    assert cost+units*V<=sum(cash[z]+draw[z] for z in fresh+parents)
                    cash[fresh[0]] -= units*V
                fresh += parents
            else:
                discount = 0
                if e in assigned:
                    out = assigned[e]
                    a = A.line[out[0]][1]
                    discount = 2*h[1]-sum(h[A.d[v]] for v in out)
                    actual = sum(debit[z] for z in fresh)
                    assert actual==sum(allowance(A.d[v])+400*10**11*(v in A.dkeys) for v in out)
                    assert discount>=actual
                    cost = 2*L_upper(p[e]-p[a],scale)-discount
                if e in A.donor_parent:
                    prior = A.donor_parent[e]
                    cost = 2*L_upper(p[e]-p[prior],scale)-discount
                for z in fresh:
                    old = A.partner[z][1]
                    y = A.d[old]-A.idx[old][e]+2
                    assert (z in debit)==(e in assigned)
                    available = cash[z]+draw[z]+debit.get(z,0)
                    assert L_upper(2*(h[A.d[z]]+h[y-1]),scale)<=available
            assert cost<=sum(cash[z]+draw[z] for z in fresh)
            charged += cost
        assert paid=={z for z in A.vertices if A.d[z]}
        # Each assignment transfer was paired with exactly one debit.
        # Restore the separate initial costs already deducted above.
        allocated = sum(cash)+initial_charge
        assert charged<=allocated+sum(draw)
        assert A.cross_claims==sum(A.stop_reserves.values())+A.gap_units
        # Each unlinked triple either gives these extra funds with the
        # signed residual, or has already supplied a successful branch.
        available = rhs+net+A.gap_units*V-4*Z*len(A.coupon)
        assert allocated+sum(saved)<=available
        return charged,available,saved,draw

    ab,ba = fund(A,B),fund(B,A)
    f,q,s,d = direction(A,B,ab,ba)
    fr,qr,sr,dr = direction(B,A,ba,ab)
    assert all(d[z]<=sr[z] and dr[z]<=s[z] for z in A.vertices)
    assert f+fr<=q+qr
    stats['joint payment checks'] += 1


def one(n, word, h, scale):
    H = History(n, word, range(n, 2*n))
    R = History(n, tuple(a[::-1] for a in reversed(word)), [p[-1] for p in H.partner[:n]])
    assert H.d == R.d
    assert all(H.partner[z] == R.partner[z][::-1] for z in H.vertices)
    assert all(H.future[e] == {H.m-1-f for f in R.past[H.m-1-e]} for e in H.events)
    for A,B in ((H,R),(R,H)):
        check_support(A)
        check_meetings(A)
        check_groups(A,B)
        check_links(A)
    test_links(H,R)
    for A in (H,R):
        test_top(A)
        test_transfers(A)
        A.J = check_branches(A,h,scale)
    assert H.J == R.J
    check_accounts(H,R,h,scale)
    if H.Jregular is not None:
        assert H.Jregular==H.J
        stats['regular histories counted directly'] += 1
    elif H.m:
        good = min(H.good or 5,R.good or 5)
        assert good <= 4, (n,word)
        stats['first certified branch length '+str(good)] += 1
    else:
        stats['empty histories'] += 1
    W = list(accumulate(h))
    assert exp_lower(sum(W[d] for d in H.d),scale) >= H.J*UNIT
    stats['directions'] += 2
    stats['histories'] += 1
    return H.J


def run(h, scale, per_n=2000):
    assert h[0]==0 and len(h)>=16 and all(h[i]>=h[i+1]>=0 for i in range(1,15))
    print("Each history tested in both directions.")
    for n in range(1,5):
        answers = [one(n,w,h,scale) for w in exhaustive(n)]
        print(f"Exhaustive n={n}: {len(answers)} sequences, maximum J={max(answers)}")
        if n==4:
            assert (len(answers), max(answers)) == (1859,10)
    seed = 20261217
    rng = Random(seed)
    print(f"Random seed {seed}")
    for n in range(5,9):
        ans = [one(n,random_history(n,rng,i%4),h,scale) for i in range(per_n)]
        print(f"Random n={n}: {len(ans)} samples, maximum observed J={max(ans)}")
    # With the same seed and swaps only, the larger samples include
    # actual reverse claims using the paired calculation and degree envelope.
    for n,count in ((12,10),(16,1)):
        rng = Random(seed)
        ans = [one(n,random_history(n,rng,1),h,scale) for _ in range(count)]
        print(f"Large supports n={n}: {count} samples, maximum observed J={max(ans)}")
    # Two layers of swaps where every active line has degree two.
    for n,want in ((6,18),(8,47)):
        word = tuple((x,(x+1)%n) for parity in (0,1) for x in range(parity,n,2))
        result = one(n,word,h,scale)
        assert result==want
        print(f"Cycle of single links n={n}: J={result}, counted directly")
    # A third change at support size five on an internal single link.
    word = ((0,1),(2,3),(4,5),(0,2),(1,4),(3,5),(0,6))
    print("Internal single link with a third change at support five, J =",one(7,word,h,scale))
    # Exercise payment sharing, both exceptional reductions, and a
    # remaining link on the other output of the peer swap.
    word = ((0,1),(2,3),(4,5),(0,6),(4,7),(1,0,2),(5,4,3))
    print("Two peer payments sharing a swap, J =",one(8,word,h,scale))
    word = ((0,1),(2,3),(0,4),(3,5),(1,0,2),(4,5),(3,1))
    print("Peer pair with two exceptional events, J =",one(6,word,h,scale))
    word = ((0,1),(2,3),(0,4),(5,6),(3,5),(1,0,2),(3,4))
    print("Peer swap with a remaining single link, J =",one(7,word,h,scale))
    # Test a support crossing on the last change and a reverse claim
    # against a line whose final two supports exceed the credit cap.
    word = (tuple(range(9)),tuple(range(9)),(0,9))
    print("Final change at the first large support, J =",one(10,word,h,scale))
    word = (tuple(range(34)),(0,34),(0,35))+(tuple(range(34)),)*32
    print("Reverse claim beyond the credit cap, J =",one(36,word,h,scale))
    assert all(stats[name]>0 for name in (
        'two peer claims sharing one swap','peer pairs with two exceptional reductions',
        'peer payments at a linked swap','last-step exits on short lines',
        'reverse claims past the credit cap'))
    # With these repeated cycles a donor can have y greater than
    # h_1+p_C. Test the larger bounds for that case.
    word = ((0,1),(0,2),(0,3))+((2,1,4,5,6,7),)*4
    print("Singleton and long cycles on eight labels, J =",one(8,word,h,scale))
    # Long output lines give an unassigned donor with p_C < .031.
    # Fifteen untouched labels separate each of the four initial labels.
    cycle=tuple(m for i in range(4) for m in (i,*range(4+15*i,19+15*i)))
    word=((0,1),(0,2),(0,3))+(cycle,)*15
    print("Unassigned singleton with small preceding loss, J =",one(64,word,h,scale))
    assert stats['unassigned chains with p below .031']
    # Ordinary donor chains with two shared claims, a single stop,
    # or two unassigned donors from opposite outputs.
    for n,word in ((6,((0,1),(0,2),(1,3),(0,1),(2,4),(3,5))),
                   (5,((0,1),(0,2),(1,3),(0,1),(2,4))),
                   (5,((0,1),(0,2),(0,3),(2,4)))):
        print("Overlapping donor checks, J =",one(n,word,h,scale))
    # Reverse parents with p=d-1 and p=d, both at s=d.
    for n in (12,26):
        for tail in (((2,4),(0,3),(0,2)),((0,3),(0,4),(2,4))):
            word = ((0,1),(0,2))+tail+tuple((0,j) for j in range(5,n))
            print("Paired parent and child, J =",one(n,word,h,scale))
    # At p=d and s>d, the two alternatives for the forced late arrival.
    for tail in (((0,3),(1,4),(0,1),(2,4),(3,4)),
                 ((3,4),(0,4),(2,3),(1,4)),
                 ((2,3),(1,4),(1,2),(3,4))):
        word=((0,1),(0,2))+tail+tuple((0,j) for j in range(5,14))
        print("Two remaining partners, J =",one(14,word,h,scale))
    assert stats['one unseen before two changes, early arrival forced']
    assert stats['one unseen before two changes, late arrival forced']
    assert stats['saturated reverse parents']>=2 and stats['parents using the final reverse change']>=2
    word = ((0,1),(0,2),(2,4),(0,3),(0,2))+tuple((0,j) for j in range(5,12))
    word += (tuple(range(11,20)),)
    print("Paired credit beyond the support cutoff, J =",one(20,word,h,scale))
    assert stats['paired supports beyond the finite range']>=1
    # A truncated 16-couple history exercises nine-change lines separately.
    word = irving_leather(16)[:8*9]
    print("First nine Irving-Leather rounds at n=16, J =",one(16,word,h,scale))
    for n,want in ((4,10),(8,268),(16,195472)):
        result = one(n,irving_leather(n),h,scale)
        assert result==want
        print(f"Irving-Leather n={n}: J={result}")
    if per_n==2000:
        from account import five,six
        assert seen_five==five.keys() and seen_six==six.keys()
    print(f"Distinct keys seen at support size five: {len(seen_five)}")
    print(f"Distinct keys seen at support size six: {len(seen_six)}")
    for k,v in sorted(stats.items()):
        print(f"{k}: {v}")
    print("Verified J <= exp(F) on every history by lower Taylor bounds.")
    print("Certified a split or direct cycle count for every nonempty history.")
    print("Verified the two-direction charges and all opposite draws.")
    print("All tests passed.")


def read_weights():
    h = [0]
    for line in Path(__file__).with_name("weights.txt").read_text().splitlines():
        row = line.split('#')[0].split()
        if row:
            i, value = map(int,row[:2])
            assert i == len(h)
            h.append(value)
    return h


if __name__ == '__main__':
    run(read_weights(),10**15)
