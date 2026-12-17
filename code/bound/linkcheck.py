"""Rational check of the inequalities for linked initial swaps."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def lo(x):
    # Odd Taylor polynomial at a negative argument, or truncation at x>=0
    return sum(x**i / factorial(i) for i in range(22))


def hi(x):
    den = lo(-x)
    assert den > 0
    return 1 / den


def positive(f, a, b, n, parts=16):
    # Check f>0 on [a,b], given degree <= n. On each subinterval [u,v]
    # check all coefficients of (1+z)^n f((u+vz)/(1+z)) are positive.
    for j in range(parts):
        u, v = [a+(b-a)*i/parts for i in (j, j+1)]
        vals = [(1+k)**n*f((u+v*k)/(1+k)) for k in range(n+1)]
        coeff = [0]*(n+1)
        basis = [1]
        for k in range(n+1):  # Newton interpolation at 0,...,n
            for i, c in enumerate(basis):
                coeff[i] += c*vals[0]/factorial(k)
            vals = [y-x for x, y in zip(vals, vals[1:])]
            basis = [x-k*y for x, y in zip([0]+basis, basis+[0])]
        assert min(coeff) > 0, (u,v,coeff)


def check():
    H0 = list(map(Q,['.1463','.094','.062']))
    T0 = list(map(Q,['.0984','.120','.133']))
    pairs = list(combinations_with_replacement(range(3), 2))
    H = [(H0[a]+H0[b])/2 for a,b in pairs]
    t = [(T0[a]+T0[b])/2 for a,b in pairs]
    d = list(map(Q, ['.818510','.797384','.784727','.776802','.764472','.752338']))
    s0, s1 = Q('.7463'), Q('.60')
    assert 2*max(t) < Q('.27') and d == sorted(d,reverse=True)
    assert s0 < lo(-2*H[0]) and s1 < lo(-H[0]-Q('.34658'))
    for k in range(5):
        p = 2*H[0]+k*(H0[1]-H[0])/2
        assert 1+lo(-p) > Q('1.5')*hi(Q('.15')+k*Q('.01'))
    for i in range(6):
        assert hi(H[i]-Q('.34657')) < d[i] and hi(2*t[i])*d[i] < 1
        assert 1/d[i]-1 < 3*(1/d[0]-1)
        assert 3*lo(-H[i]-H[0])*s0*d[i]*(1-d[0]) > 1-d[i]
    assert hi(Q('.19'))*d[0] < 1 and 3*s0*s1 > hi(Q('.19'))
    for i,j in combinations_with_replacement(range(6), 2):
        D, E = d[i], d[j]
        for s in (s0, s1):
            A = (lo(-H[i]-H[j])*10**6//1)*s/10**6
            B = hi(t[i]+t[j]-(Q('.04') if s==s1 else 0))
            assert 0 < A < 1 and D*E*B**2 < 1 and B*d[0]**2 < 1
            def poly(w, second=False):
                if second:
                    k = -2*(1+s)*(d[0]*w-1)
                    g = 2*s*(1-d[0]**2*w)-k
                    z = Q(1,2)
                else:
                    g, k = w-1, (1+s)*(1-d[0]*w)
                    z = Q('.43') if j-i>=2 else Q(1,2)
                assert s/(1+s) <= z <= 1/(1+s)
                def C(v,p):
                    return g-(g+k)*A**2*v+k*A*(1-p+p*v)
                L = g-(g+k)*A**2+k*A
                R = g-(g+k)*A**2*D*E+k*A*(z*D+(1-z)*E)
                return 4*B**2*w**2*C(D,z)*C(E,1-z)-(L*w*w+R*B**2)**2
            positive(poly,Q(1),1/d[0],6)
            if B > 1/d[0]:
                assert D*(B*d[0])**2 < 1
                positive(lambda w: poly(w, True),1/d[0],B,6)
    print('Link inequalities passed for all 21 pairs of output types.')


if __name__ == '__main__':
    check()
