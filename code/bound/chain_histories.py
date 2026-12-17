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
    # and reverse occurrences of Section 13. Book each occurrence individually.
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


def check_child_payments(H,h,scale,lines,up,down,loss,J,full,upper,linked):
    """Check all support-four second changes by children and their funding."""
    from account import V
    assert 0<=V<=75*10**12
    H.grants,H.stop_reserves = set(),{}
    H.cross_claims,H.gap_units = 0,0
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
                assert len(people)==2
                bonus += 2*h[1]-sum(h[H.d[z]-int(z in old)] for z in people)
                assert all(lines[z]&~up[D]&~(1<<A)==1<<C for z in people)
            assert bonus>=400*10**12*k
            assert loss(up[D]|down[C])>=loss(up[D])+a+last+u+bonus
            assert J(full)==(J(full&~up[A])+J(full&~up[C]&~(1<<A))
                             +J(full&~up[D]&~down[C])+J(full&~down[C]&~down[D]))
            witnesses.append(upper(loss(down[C]))+upper(loss(up[C])))
            omitted = upper(q)+upper(loss(up[C])+a+first)
            witnesses.append(omitted+upper(loss(down[C])))
            witnesses.append(omitted+upper(loss(up[D])+a+last+u+400*10**12*k)+upper(cost_all))
            stats['shared-swap orders'] += 1
        if not any(stops.values()):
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
    assert H.grants=={z for z in H.child if H.d[z]>=2 and H.s[H.line[z][2]]==4}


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
    def flat_list(seq):
        return (len(seq) in (3,4) and H.flat.issuperset(seq) and
                all(v in H.singles[u] for u,v in zip(seq,seq[1:])) and
                (len(seq)==4 or seq[0] in H.singles[seq[-1]]))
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
    for size in range(1,min(4,len(H.initial))+1):
        for seq in permutations(sorted(H.initial),size):
            flat = flat_list(seq)
            flat_estimate = 0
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
                if flat:
                    count = 0 if not earlier else 2 if size==3 and a==seq[-1] else 1
                    credit = count*2*(h[1]-h[2])
                    assert credit <= extra
                    flat_estimate += upper(loss(up[a])+included+credit)
                earlier |= 1<<a
                included += p[a]
            if flat:
                assert flat_estimate + upper(included) <= UNIT
                stats['flat ordered lists size '+str(size)] += 1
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
            if A in linked:
                assert A not in extra
                extra[A]=(C,u,savings)
                stats['linked parent']+=1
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
        for size in range(1,min(3,len(linked))+1):
            for seq in permutations(sorted(linked),size):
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


seen_five = set()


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


def five_key(A,z,i):
    # Reconstruct the still-unmet labels and their first arrival times
    # directly, independently of the multiset update in check_accounts.
    arrival = {}
    for j,e in enumerate(A.line[z][1:i],1):
        for x in A.S[e]:
            arrival.setdefault(x,j)
    met = {A.label[p] for p in A.partner[z][:i]}
    waiting = tuple(sorted(v for x,v in arrival.items() if x not in met))
    return previous_kind(A,z,i),i,waiting,A.arr[z][i]


def test_five(H):
    """Check every actual five-label transfer and its restriction to five labels."""
    from account import five
    H.five = {}
    balances = Counter()
    for e in H.events:
        if H.s[e]!=5:
            continue
        T = frozenset(H.S[e])
        for z in H.people[e]:
            i = H.idx[z][e]
            key = five_key(H,z,i)
            assert key in five and (z,i) not in H.five
            seen_five.add(key)
            H.five[z,i] = key
            balances[T] += five[key]
            stats['five-label adjustments'] += 1
    for T,total in balances.items():
        assert total<=0
        # The events with support contained in T form an ideal.
        # Replay it with both sexes renumbered by the original couples.
        names = {x:j for j,x in enumerate(sorted(T))}
        events = [e for e in H.events if H.S[e]<=T]
        kept = set(events)
        assert all(H.past[e]<=kept for e in events)
        word = tuple(tuple(names[x] for x in H.word[e]) for e in events)
        P = History(5,word,range(5,10))
        check = 0
        for j,e in enumerate(events):
            assert P.S[j]=={names[x] for x in H.S[e]}
            if P.s[j]!=5:
                continue
            for z in H.people[e]:
                w = names[H.label[z]] + (5 if z>=H.n else 0)
                i = H.idx[z][e]
                assert w in P.people[j] and P.idx[w][j]==i
                key = five_key(P,w,i)
                assert key==H.five[z,i]
                check += five[key]
        assert check==total
    stats['five-label supports balanced and replayed'] += len(balances)


def test_top(H):
    """Call after check_links(H). Amounts are in units of 1/100000."""
    from account import double
    degree = Counter(q for a, b, *_ in H.links for q in (a,b))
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
        due = (12000 if H.d[z] == 3 else 13300) + 1575
        if how in ('assigned','double'):
            assert due*10**10 <= double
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
                donors[e] += 1575
        stats['support-five extra payment, '+how] += 1
    assert all(t <= 2*3150 for t in donors.values())


@lru_cache(None)
def L_lower(twice_x,scale):
    """Lower counterpart of L_upper for checking convexity savings."""
    assert 0 < twice_x <= 64*scale
    # At x<=32 the exponential tail starting at term 128 is at most
    # twice this term. Round up in Horner's rule, then log down.
    a = 2*UNIT
    for j in range(128,0,-1):
        m = 2*scale*j
        a = UNIT+(a*twice_x+m-1)//m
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
                         credit,need,boost,E,X,d2,double,five)
    assert scale==10**15 and table[:len(h)]==h and 2*top<=V and top==1575*10**10
    W = list(accumulate(h))
    # Each single-link degree-two cost L(2h_2) and its matching term in
    # Z cancel exactly. Use the very same integer on both sides below.
    Z = L_upper(4*h[2],scale)-2*h[1]-4*h[2]
    assert Z<=117*10**12

    def direction(A,RH):
        def loss(events):
            return sum(W[A.d[z]]-W[A.d[z]-sum(e in events for e in A.line[z][1:])]
                       for z in A.vertices)
        p = {e:loss(A.past[e]) for e in A.events if A.new[e]}
        rhs = sum(len(A.new[e])*loss(A.future[e]) for e in p)
        assert rhs==sum(A.s[e]*h[i] for row in A.line for i,e in enumerate(row[1:],1))
        cash,saved,draw = ([0]*len(A.vertices) for _ in range(3))
        grants = set()
        pool = Counter()

        # Check transfers at each partnership. The small and large
        # support inequalities are disjoint.
        for e,pairs in enumerate(A.out):
            s = A.s[e]
            for x,w in pairs:
                u,v = A.arr[x][A.idx[x][e]],A.arr[w][A.idx[w][e]]
                if 5<=s<=K:
                    assert phi[s,u]+phi[s,v]<=0
                if s>K:
                    assert G[u-1]+G[v-1]<=max(G[s//2-1]+G[(s+1)//2-1],G[s-2])

        for z in A.vertices:
            t = A.d[z]
            if t==0:
                continue
            f = A.line[z][1]
            sizes = [1]+[A.s[e] for e in A.line[z][1:]]
            if f in A.initial:
                kind = ('A' if t==1 else 'P' if sizes[2]==3 else 'S' if sizes[2]>=5
                        else 'F' if t==2 else 'D' if sizes[3]==4 else 'L')
            else:
                kind = 'O' if sizes[1]>=4 else 'C' if z in A.child else 'T'
            assert (kind=='P')==(z in A.parent) and (kind=='C')==(z in A.child)
            assert kind!='T' or len(A.new[f])==3
            target = need(kind,t)
            if kind=='F':
                assert target==0
            required_top = top if kind=='L' and sizes[3]==5 else 0
            # Reconstruct the state and the available amount along the
            # small prefix. Include the first large-support payment once.
            waiting, balance, exited = [],0,False
            for i,e in enumerate(A.line[z][1:],1):
                s,u = sizes[i],A.arr[z][i]
                if not exited:
                    previous = i+len(waiting)
                    assert previous==sizes[i-1]<=s
                    if kind=='C' and i==2 and s==4:
                        assert z in A.grants and z not in grants
                        grants.add(z)
                        balance += V
                        stats['child donor payments'] += 1
                        stats['payments to degree-two children'] += int(t==2)
                        stats['payments with third support four'] += int(t>=3 and sizes[3]==4)
                    if i==3:
                        balance += required_top
                if s<=K:
                    assert not exited
                    if s==5:
                        key = previous_kind(A,z,i),i,tuple(waiting),u
                        assert key==A.five[z,i] and key in five
                        balance += five[key]
                    waiting += [i]*(s-previous)
                    waiting.remove(u)
                    assert len(waiting)+i+1==s
                    if s>=5:
                        balance += ((s-max(4,i+1))*(h[i]-g[i])+G[i-1]-G[u-1]
                                    -b[i]+phi[s,u])
                    stats['small support transitions'] += 1
                else:
                    # Compare twice the amount, avoiding half-unit rounding.
                    Q = max(G[s//2-1]+G[(s+1)//2-1],G[s-2])
                    amount = (s-max(4,i+1))*(h[i]-g[i])+G[i-1]-b[i]-R(i,s)
                    assert 2*amount-Q>=2*big[i]
                    if not exited:
                        assert i<=K
                        exited = True
                        balance += big[i]
                        if i==t and i>=2:
                            assert sizes[i-1]==previous
                            balance -= R(i-1,previous)
                        assert balance>=target
                        stats['exits from small supports'] += 1
                    if K<=i<=t<=D:
                        assert 2*X(i,s)==2*(amount-big[i])-Q
                        assert X(i,s)+g[i]*max(0,s-t-1)>=E(i,t,0)
                        stats['degree envelope occurrences'] += 1
            if not exited:
                s = sizes[t]
                assert sizes[t-1]==s-waiting.count(t)-(A.arr[z][t]==t)
                balance += sum(G[t]-G[u-1]-mu[t]-(nu[t] if u<t else 0) for u in waiting)
                balance -= R(t,s)+R(t-1,s-waiting.count(t))
                assert balance>=target
                stats['small support endings'] += 1

            # Reserve on the actual last two supports, even if no
            # opposite claim will be made. The degree bonus is already in H.
            if t>=2:
                for i,rate in ((t,mu[t]),(t-1,nu[t])):
                    s = sizes[i]
                    available = rate*max(0,s-t-1)
                    if K<=i<=t<=D:
                        assert rate==g[i]
                        available += X(i,s)-E(i,t,0)
                        assert available>=E(i,t,s)-E(i,t,0)>=0
                    saved[z] += R(i,s)+available
                if kind=='O' and t==2:
                    saved[z] += d2
            assert H[t]==sum((i+1)*h[i]+b[i] for i in range(1,t+1))+boost(t)
            cash[z] = H[t]+min(sizes[1]-2,2)*h[1]+target-required_top
            if t>=2 and sizes[2]>=4:
                cash[z] += h[2]
            if kind=='O':
                cash[z] -= V+d2*(t==2)
                if sizes[1]==5:
                    pool[f] += V

            if t>=2 and (kind=='C' or (kind=='O' and len(A.new[f])==1)):
                old = A.partner[z][1]
                j = A.idx[old][f]
                y = A.d[old]-j+2
                assert RH.s[RH.line[z][t]]>=y and RH.s[RH.line[z][t-1]]>=y-1
                if t==2 and y>=5:
                    assert RH.s[RH.line[z][1]]>=4 and RH.partner[z][1]==old
                    assert RH.d[old]-RH.idx[old][RH.line[z][1]]+2==j+2
                    stats['degree-two reverse bonuses'] += 1
                if K<=t<=D and y>t+1:
                    stats['reverse draws using degree envelopes'] += 1
                draw[z] = credit(t,y)
                assert draw[z]>=0
                stats['reverse draws'] += 1
        assert grants==A.grants
        # Ordinary donations are already covered by the ordinary deposits.
        # Shared-swap grants will be debited to stopping or unlinked reserves.
        assert sum(cash)+sum(saved)+sum(pool.values())<=rhs+A.cross_claims*V

        # Assignments consume one payment from each of two distinct
        # people, or use the discount on the assigned singleton below.
        assigned = {}
        for f,outputs in A.assign.items():
            for x,out in zip(sorted(A.new[f]),outputs):
                for giver,z in zip((x,A.partner[x][0]),out):
                    cash[z] += double
                    cash[giver] -= double
                if len(A.new[f])==1:
                    assert f not in assigned
                    assigned[f] = out
        degree = Counter(v for a,c,*_ in A.links for v in (a,c))
        net = 0
        for a,c,left,right,_ in A.links:
            doubled = (a,c) in A.double
            leaf = min(degree[a],degree[c])==1
            for z in left+right:
                t = A.d[z]
                if doubled:
                    amount = 150*10**12 if t==2 else double
                else:
                    amount = Z if t==2 else (120 if t==3 else 133)*10**12
                    if t>=3:
                        third = A.line[z][3]
                        if leaf:
                            amount += top
                            stats['leaf link increments'] += 1
                        elif A.s[third]==5:
                            y, = A.S[third]-A.S[A.line[z][2]]
                            event = A.line[y][1]
                            pool[event] -= top
                            assert pool[event]>=0
                            cash[z] += top
                net += amount
                cash[z] += amount
        # A vertex with two distinct neighbors and mixed degrees can
        # spend .04. A linked vertex with terminal output can spend .32.
        # These two cases do not share a vertex.
        charged = 0
        paid = set()
        for a in A.initial:
            ds = [A.d[z] for z in A.people[a]]
            terminal = a in degree and 1 in ds
            mixed = len(A.singles.get(a,{}))==2 and 2 in ds and max(ds)>2
            assert not (terminal and mixed)
            gap = (320*terminal+40*mixed)*10**12
            if gap:
                assert A.people[a].isdisjoint(A.parent)
            if len({h[d] for d in ds})>1:
                assert 4*L_upper(p[a],scale)+gap<=sum(L_lower(4*h[d],scale) for d in ds)
            else:
                assert not gap and p[a]==4*h[ds[0]]
            net -= gap
            # For initial swaps we charge the separate convexity bounds,
            # retaining the saving above and cancelling Z symbolically.
            separate = sum(L_upper(4*h[d],scale) for d in ds)
            charged += separate-gap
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
                        assert sub<=cash[z]+draw[z]+cash[v]
                elif sum(A.d[z]==1 for z in fresh)==1:
                    # The continuing child has degree t. At t=2 the
                    # parent's degree decides which of the bounds pays.
                    child, = [z for z in fresh if A.d[z]>1]
                    if A.d[child]==2:
                        assert p[e]>=2*(h[1]+h[2])
                        if A.d[A.child[child]]<=4:
                            assert p[e]>=2*(h[1]+h[2]+h[4])
                            stats['mixed stops with short parent'] += 1
                        else:
                            assert draw[child]>=d2
                            stats['mixed stops using reverse bonus'] += 1
                    else:
                        assert p[e]>=2*h[1]+h[2]
                    assert cost+2*V<=sum(cash[z]+draw[z] for z in fresh+parents)
                    if e in A.stop_reserves:
                        assert A.stop_reserves[e]==2
                        cash[fresh[0]] -= 2*V
                fresh += parents
            else:
                if e in assigned:
                    out = assigned[e]
                    a = A.line[out[0]][1]
                    discount = 2*h[1]-sum(h[A.d[v]] for v in out)
                    assert discount>=2*double
                    cost = 2*L_upper(p[e]-p[a],scale)-discount
                for z in fresh:
                    old = A.partner[z][1]
                    y = A.d[old]-A.idx[old][e]+2
                    available = cash[z]+draw[z]+double*(e in assigned)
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
        assert allocated+sum(saved)<=rhs+net+A.gap_units*V
        return charged,rhs+net+A.gap_units*V,saved,draw

    f,q,s,d = direction(A,B)
    fr,qr,sr,dr = direction(B,A)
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
        test_top(A)
        test_five(A)
        A.J = check_branches(A,h,scale)
    assert H.J == R.J
    check_accounts(H,R,h,scale)
    if H.m:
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
    # actual reverse claims whose last two ranks use the degree envelope.
    for n,count in ((12,10),(16,1)):
        rng = Random(seed)
        ans = [one(n,random_history(n,rng,1),h,scale) for _ in range(count)]
        print(f"Large supports n={n}: {count} samples, maximum observed J={max(ans)}")
    # Two rounds shifted by one person give a cycle of single links.
    # They specifically exercise the three- and four-swap inequalities.
    for n,want in ((6,18),(8,47)):
        word = tuple((x,(x+1)%n) for parity in (0,1) for x in range(parity,n,2))
        before = stats.copy()
        result = one(n,word,h,scale)
        assert result==want
        good = next(k for k in (1,2,3,4) if
                    (stats-before)['first certified branch length '+str(k)])
        print(f"Cycle of single links n={n}: J={result}, certified branch length {good}")
    # A third change at support size five on an internal single link.
    word = ((0,1),(2,3),(4,5),(0,2),(1,4),(3,5),(0,6))
    print("Internal single link with a third change at support five, J =",one(7,word,h,scale))
    # A truncated 16-couple history exercises nine-change lines separately.
    word = irving_leather(16)[:8*9]
    print("First nine Irving-Leather rounds at n=16, J =",one(16,word,h,scale))
    for n,want in ((4,10),(8,268),(16,195472)):
        result = one(n,irving_leather(n),h,scale)
        assert result==want
        print(f"Irving-Leather n={n}: J={result}")
    if per_n==2000:
        from account import five
        assert seen_five==five.keys()
    print(f"Distinct keys seen at support size five: {len(seen_five)}")
    for k,v in sorted(stats.items()):
        print(f"{k}: {v}")
    print("Verified J <= exp(F) on every history by lower Taylor bounds.")
    print("Certified a successful event or ordered list for every nonempty history.")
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
