"""Integer proof of 41 delta_4 <= 458 delta_3 and 50 delta_4 <= 559 delta_3 for deficient antichains. Requires Python 3.10+."""
from fractions import Fraction
from itertools import product
from math import comb

assert __debug__

def early(n, t):
    # At most three maximal points in the small-past ideal.
    best = 0
    for l in (1, 2, 3):
        for a in product(range(2, n+1), repeat=l):
            if sum(a) > n:
                continue
            private = [min(t, 2 if x == 3 else
                           5 if x == 4 and l == 3 else comb(x, 2)) for x in a]
            left = [t-u for u in private]
            overlap = min(sum(left)//2, sum(left)-max(left))
            best = max(best, sum(private)+overlap)
    return best

def pair_caps(n):
    # Width at most three. The link identities use 5-event windows.
    L = [early(n, j) for j in range(n)]
    s = n-6
    def row(d):
        k, r = divmod(max(0, d-4), 2)
        return k*((s-1)*(s-2)+2) + r*comb(s, 2)
    P = []
    for m in range(comb(n, 2)+1):
        t = min(n, m//2)
        R = 4*n*t-10*n-2*sum(L[:t])
        q = [row(d)-(m+5-2*t)*max(0, 4-d) for d in range(n)]
        upper = {0: 0}
        for _ in range(n):
            new = {}
            for x, v in upper.items():
                for d, cost in enumerate(q):
                    if x+d <= 2*m:
                        z = v+cost
                        if x+d not in new or new[x+d] < z:
                            new[x+d] = z
            upper = new
        windows = (4*(n-2)*m + upper[2*m] - 2*R)//4
        P.append(min(m*m//3, windows))
    assert min(P) >= 0
    print("n", n, "early", L, "largest pair cap", max(P))
    return P

F, G = pair_caps(12), pair_caps(10)
# Check the fractional decomposition on all six unordered color pairs.
for i in range(3):
    for j in range(i, 3):
        scaled = 4 + 2*(j <= 1) + 6*(j == 0) - (i >= 1) - (i >= 1 and j <= 1)
        assert 12 <= scaled*(1+i+j)

worst = (Fraction(0), 0, 0, 0)
for m in range(1, 67):
    for g in range(min(m, 45)+1):
        for h in range(m-g+1):
            # m-g-h vertices have two further incompatible incidences.
            a = F[m]
            b = F[g+h]
            c = G[g]
            # Upper bound for 12 times the weight of the assigned 4-sets.
            top = 4*a+2*b+6*c-max(0, a-c-g*(m-g))-max(0, b-c-g*h)
            # Exact value of 12 times the weight of the assigned triples.
            bottom = 12*g+6*h+4*(m-g-h)
            assert 41*top <= 458*bottom
            assert 50*top <= 559*bottom
            worst = max(worst, (Fraction(top, bottom), m, g, h))
print("largest ratio", worst[0], "at m,g,h =", *worst[1:])
