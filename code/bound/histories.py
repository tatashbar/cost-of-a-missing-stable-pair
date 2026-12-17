"""Reproducible structural tests for exchange histories. Python 3.10+, standard library.

Cycles are tuples of men: each receives the next man's current partner.
Number men 0..n-1 and women n..2n-1. A label is the man of a starting
couple in the direction in question. Person IDs survive reversal. Events
are zero-based and indices along lines are one-based. The only relabeling
in the exhaustive test puts every initial matching in identity form.
"""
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
        self.parent, self.child, self.donor, self.possible = {}, {}, {}, {}
        self.links, self.assign = [], defaultdict(list)
        self.short = set()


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
    # Abdul-Hadi meeting and initial-swap improvement. Early-arrival fees
    # represented by two counts, for u=1 and u=2 respectively.
    phi = [[0,0] for _ in H.vertices]
    for e, pairs in enumerate(H.out):
        s = H.s[e]
        for x, w in pairs:
            for z, t in ((x,w), (w,x)):
                i, j = H.idx[z][e], H.idx[t][e]
                u, v = H.arr[z][i], H.arr[t][j]
                assert 1 <= u <= i and 1 <= v <= j and u + v <= s
                if H.line[z][1] in H.initial and s >= 3:
                    assert v <= s-2
                if u <= 2 and v >= 4:
                    phi[z][u-1] += 1
                    stats['fees u='+str(u)] += 1
    # In the basis (V-W,W), the two coefficients are count_V and
    # count_V+count_W. Test the line bound uniformly for V>=W>=0.
    for z in H.vertices:
        s1, s2, s3 = ([H.s[e] for e in H.line[z][1:4]] + [0]*3)[:3]
        # Keep the earlier fee check for comparison.
        a, b = phi[z]
        a -= (s1-1 if s1 >= 5 else 0) + 2*(s2 >= 5)
        b -= max(s2-4, 0) + (s3 >= 5)
        assert a <= 1 and a+b <= 0
        if a > 0:
            assert a+b == 0 and s1 >= 3 and s2 == 4 < s3
            remaining = H.S[H.line[z][2]] - {H.label[t] for t in H.partner[z][:3]}
            assert len(remaining) == 1 and remaining <= H.S[H.line[z][1]]
            H.short.add(z)
            stats['line shortfalls'] += 1
        # Joined system, W=0. An initial swap participant can never
        # meet again either label visible after the first movement.
        d = H.d[z]
        ordinary = s1 != 2
        paid = (s1-3 if s1>=5 else 0) + 2*(s2>=5 and ordinary)
        owed = phi[z][0]
        assert ordinary or owed == 0
        assert max(0, owed-paid) == int(z in H.short)
        if d==2 and s1>=5:
            assert paid-owed >= 2
            stats['degree-2 bonuses'] += 1
        if d==2 and ordinary and s2>=5:
            assert paid-owed >= 1
            stats['degree-2 noninitial s2>=5'] += 1


def check_groups(H, R):
    # Ghorbani--Mnich and Abdul-Hadi small supports, parent-child pairs,
    # and reverse occurrences. Book each occurrence individually.
    claimed = set()

    def claim(z,i,s):
        assert (z,i) not in claimed
        claimed.add((z,i))
        e = R.line[z][i]
        assert R.s[e] >= s
        if i == H.d[z] == 2 and s>=5:
            # A shared second movement in this direction is the first
            # reverse change. The partner's reverse index there is >=3.
            assert R.line[z][1] not in R.initial
            assert R.s[R.line[z][1]] >= s-1
            stats['eligible reverse bonuses'] += 1
        # Only unused delay funds from never-met labels can be reclaimed.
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
    assert not H.short.intersection(H.parent)


def check_donors(H):
    # Donor lemma and ownership. Test the larger structural
    # trigger as well, independent of whether the actual charge arises.
    possible = H.possible
    for c in H.child:
        if H.d[c] < 2:
            continue
        B,C = H.line[c][1:3]
        if H.s[C] != 4:
            continue
        y, = H.S[C] - H.S[B]
        if H.label[H.partner[c][2]] != y:
            continue
        donor = next(z for z in H.people[C] if (z<H.n)==(c<H.n) and H.label[z]==y)
        assert H.new[C] == {y} and len(H.out[C]) == 2
        assert H.partner[donor][1] == H.partner[c][1] and H.idx[donor][C] == 1
        assert H.d[donor] == 1 or H.s[H.line[donor][2]] >= 5
        assert donor not in H.short and donor not in possible
        possible[donor] = c
        stats['structural donor candidates'] += 1
        if c in H.short:
            H.donor[donor] = c
            stats['actual donations'] += 1
    assert set(H.donor.values()) == H.short.intersection(H.child)
    assert not H.short.intersection(H.donor)
    for z in H.short - H.child.keys():
        e = H.line[z][1]
        assert e not in H.initial and (len(H.new[e])>=2 or H.s[e]==4)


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
        if len(H.new[f])==1:
            for z in H.people[f]:
                if H.idx[z][f] == 1:
                    assert z not in H.donor
                    stats['assignment + own shortfall'] += int(z in H.short)
    for donor,c in H.possible.items():
        if H.d[c]<3 or H.s[H.line[c][3]]>=5:
            assert not H.assign.get(H.line[donor][1])
            stats['donor nonassignments'] += 1
    mult = Counter((a,b) for a,b,_,_,_ in H.links)
    assert all(k<=2 for k in Counter(j for a,b,_,_,_ in H.links for j in (a,b)).values())
    H.double = {pair for pair,k in mult.items() if k==2}
    for a,b in H.double:
        assert H.future[a]-{a} == H.future[b]-{b}
    for a,b,A,B,e in H.links:
        if mult[a,b]==1:
            assert all(H.d[z]<=2 or H.s[H.line[z][3]]>=5 for z in A+B)
            stats['single edges'] += 1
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


def check_branches(H, h, scale):
    # Exact ideal counts by include/exclude at a middle event. Check
    # every single-event split and every ordered list of 1..3 initial swaps.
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
    for size in range(1,min(3,len(H.initial))+1):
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
    J.cache_clear()
    loss.cache_clear()
    return total


def extra(H, R, h):
    """Check the arguments of L against the original inclusive-past loss."""
    W = list(accumulate(h))
    surplus = set()
    linked = {a for x,y,_,_,_ in H.links for a in (x,y)}
    for a in linked:
        if any(H.d[z]==1 for z in H.people[a]):
            assert H.people[a].isdisjoint(H.parent)
    for e in H.events:
        if not H.new[e]:
            continue
        k = [sum(f in H.past[e] for f in H.line[z][1:]) for z in H.vertices]
        actual = sum(W[d]-W[d-j] for d,j in zip(H.d,k))
        fresh = [z for z in H.people[e] if H.idx[z][e]==1]
        assert len(fresh)==2*len(H.new[e])
        estimate = sum(h[H.d[z]] for z in fresh)
        if len(fresh)==2 and H.s[e] in (3,4):
            # Opposite-sex old partners, distinct on the two sides.
            for z in fresh:
                p = H.partner[z][1]
                a, u = H.d[p], H.idx[p][e]
                assert k[p] == u
                estimate += W[a]-W[a-u]
                if H.s[e]==3:
                    A = H.line[p][1]
                    other, = [v for v in H.people[A] if (v<H.n)==(p<H.n) and v!=p]
                    b = H.d[other]
                    estimate += h[b]
                    if a>=3 and h[b] < h[a]:
                        # This includes every stricter threshold h_b < c h_a
                        # with c<=1. Each side can draw this saving only once.
                        side = (A,p<H.n)
                        assert side not in surplus
                        surplus.add(side)
                        stats['possible convexity savings'] += 1
        assert estimate <= actual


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


@lru_cache(None)
def accounts_data():
    lines = Path(__file__).with_name("weights.txt").read_text().splitlines()
    V,lam,_ = map(int,lines[1].split()[1:])
    rows = [(0,)*6]+[tuple(map(int,row.split())) for row in lines[3:] if row.strip()]
    _,h,g,b,r,k = zip(*rows)
    G = list(accumulate(g))
    base = list(accumulate((i+1)*h[i]+b[i] for i in range(len(h))))
    return V,lam,h,g,b,r,k,G,base


def check_accounts(H,R,h,scale):
    """Check local payments, reverse credits, and the entire two-direction sum."""
    V,lam,table,g,b,r,k,G,base = accounts_data()
    assert scale==10**15 and tuple(h)==table
    eps2,eps3,eps4 = 984*10**11,120*10**12,133*10**12
    xi = eps4-eps3
    half_terminal = 16*10**13
    W = list(accumulate(h))

    def reserve(i,s):
        return r[i]*max(0,s-k[i])

    def forward(A):
        # Recompute both drops directly, using the full line degrees.
        def loss(events):
            return sum(W[A.d[z]]-W[A.d[z]-sum(e in events for e in A.line[z][1:])]
                       for z in A.vertices)
        lhs = sum(2*len(A.new[e])*L_upper(loss(A.past[e]),scale)
                  for e in A.events if A.new[e])
        rhs = sum(len(A.new[e])*loss(A.future[e]) for e in A.events if A.new[e])
        assert rhs == sum(A.s[e]*h[i] for row in A.line for i,e in enumerate(row[1:],1))
        cash, saved, draw = ([0]*len(A.vertices) for _ in range(3))
        for z in A.vertices:
            t = A.d[z]
            if not t:
                continue
            first = A.line[z][1]
            initial = first in A.initial
            cash[z] = base[t] + min(2,A.s[first]-2)*h[1]
            for i,e in enumerate(A.line[z][1:],1):
                s = A.s[e]
                cash[z] += h[2]*(i==2 and s>=4) + lam*(i==1 and s>=5)
                if initial and s>=5:
                    cash[z] += eps4*(i==2)+(lam-eps4)*(i==3)+xi*(i==t==3)
                saved[z] += reserve(i,s)+g[i]*max(0,s-t-1)-xi*(i==t==3 and s>=5)
            if t==2 and not initial and A.s[A.line[z][2]]>=5:
                saved[z] += V*(1+int(A.s[first]>=5))
            if t>=2 and (z in A.child or (A.s[first]==4 and len(A.new[first])==1)):
                p = A.partner[z][1]
                y = A.d[p]-A.idx[p][first]+2
                if z in A.child:
                    assert y==A.d[p]
                draw[z] = (reserve(t-1,y-1)+reserve(t,y)+g[t-1]*max(0,y-t-2)
                           +g[t]*max(0,y-t-1)+V*((y>=5)+(y>=6))*(t==2)
                           -xi*(t==3 and y>=5))
                assert draw[z]>=0
        # Verify the two endpoint balances after their respective withdrawals.
        for e,pairs in enumerate(A.out):
            s = A.s[e]
            for x,w in pairs:
                margin = 0
                for z,p in ((x,w),(w,x)):
                    i = A.idx[z][e]
                    u,v = A.arr[z][i], A.arr[p][A.idx[p][e]]
                    margin += (max(0,s-max(4,i+1))*(h[i]-g[i])+G[i-1]-G[u-1]
                               -b[i]-reserve(i,s)+V*(u==1 and v>=4))
                    if s>=5:
                        if A.line[z][1] in A.initial and i in (2,3):
                            margin -= eps4 if i==2 else lam-eps4
                        else:
                            margin -= ((s-3)*V+lam)*(i==1) + 2*V*(i==2)
                assert margin>=0
        assert sum(cash)+sum(saved)-len(A.short)*V <= rhs
        # Move shortfalls and assignment payments exactly once per person.
        for z in (A.short-A.child.keys()) | A.donor.keys():
            cash[z] -= V
        for e,outputs in A.assign.items():
            for x,(man,woman) in zip(sorted(A.new[e]),outputs):
                for giver,receiver in ((x,man),(A.partner[x][0],woman)):
                    cash[giver] -= lam
                    cash[receiver] += lam
        linked = {x for a,b0,_,_,_ in A.links for x in (a,b0)}
        net = 0
        for a,b0,left,right,_ in A.links:
            for z in left+right:
                t = A.d[z]
                if (a,b0) in A.double:
                    payment = (15 if t==2 else 19)*10**13
                else:
                    payment = eps2 if t==2 else eps3 if t==3 else eps4
                cash[z] += payment
                net += payment
        for a in linked:
            for z in A.people[a]:
                if A.d[z]==1:
                    cash[z] -= half_terminal
                    net -= half_terminal
        assert sum(cash)+sum(saved) <= rhs+net
        # Pool each initial swap separately by sex, including its own
        # parent-child charges. All other first groups pay person by person.
        paid = set()
        for a in A.initial:
            for male in (True,False):
                x,y = [z for z in A.people[a] if (z<A.n)==male]
                cost = 2*L_upper(2*(h[A.d[x]]+h[A.d[y]]),scale)
                members = [x,y]
                for z in (x,y):
                    if z in A.parent:
                        c = A.parent[z]
                        members.append(c)
                        arg = h[A.d[z]-1]+h[A.d[x]]+h[A.d[y]]+h[A.d[c]]
                        cost += L_upper(2*arg,scale)
                assert cost <= sum(cash[z]+draw[z] for z in members)
                assert paid.isdisjoint(members)
                paid.update(members)
        for z in A.vertices:
            if not A.d[z] or z in paid:
                continue
            e = A.line[z][1]
            assert z not in A.child and e not in A.initial
            arg = h[A.d[z]]
            if len(A.new[e])>=2:
                arg *= 2
            elif A.s[e]==4:
                p = A.partner[z][1]
                arg += W[A.d[p]]-W[A.d[p]-A.idx[p][e]]
            assert L_upper(2*arg,scale) <= cash[z]+draw[z]
        assert lhs <= sum(cash)+sum(draw)
        return lhs,rhs+net,saved,draw

    f,q,s,d = forward(H)
    fr,qr,sr,dr = forward(R)
    assert all(d[z]<=sr[z] and dr[z]<=s[z] for z in H.vertices)
    assert f+fr <= q+qr
    stats['two-direction payment checks'] += 1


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
        check_donors(A)
        check_links(A)
        A.J = check_branches(A,h,scale)
    assert H.J == R.J
    for A,B in ((H,R),(R,H)):
        extra(A,B,h)
    check_accounts(H,R,h,scale)
    if H.m:
        good = min(H.good or 4,R.good or 4)
        assert good <= 3, (n,word)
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
    # Two rounds shifted by one person give a cycle of single links.
    # They specifically exercise the three-swap inequality.
    for n,want in ((6,18),(8,47)):
        word = tuple((x,(x+1)%n) for parity in (0,1) for x in range(parity,n,2))
        before = stats.copy()
        result = one(n,word,h,scale)
        assert result==want
        good = next(k for k in (1,2,3) if
                    (stats-before)['first certified branch length '+str(k)])
        print(f"Cycle of single links n={n}: J={result}, certified branch length {good}")
    for n,want in ((4,10),(8,268),(16,195472)):
        result = one(n,irving_leather(n),h,scale)
        assert result==want
        print(f"Irving-Leather n={n}: J={result}")
    for k,v in sorted(stats.items()):
        print(f"{k}: {v}")
    print("Verified J <= exp(F) on every history by lower Taylor bounds.")
    print("Verified joint charges <= twice the future drops + net link payments.")
    print("Certified a successful event or ordered list for every nonempty history.")
    print("All tests passed.")


def read_weights():
    h = [0]
    for line in Path(__file__).with_name("weights.txt").read_text().splitlines():
        row = line.split('#')[0].split()
        if row:
            i, value, g, b, r, k = map(int,row)
            assert i == len(h)
            h.append(value)
    return h


if __name__ == '__main__':
    run(read_weights(),10**15)
