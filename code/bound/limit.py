"""Optional exact lower bound on the base attainable with the paper's conditions.
This calculation is independent of the upper bound. See Section 13 of the paper.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import factorial

if not __debug__:
    raise RuntimeError("Leave assertions enabled.")

# Variables are h[i], g[i], b[i] and lambda. Accumulate a nonnegative
# combination of constraints of the form linear expression >= constant.
n = 460
h, g, b = ([Q(0)]*(n+1) for _ in range(3))
lam = rhs = Q(0)
unit = 10**27

def smalllog(x):
    assert 1 <= x <= 2
    a = (x-1)/(x+1)
    p = int(unit*a)
    out = 0
    for j in range(1,61,2):
        out += 2*p//j
        p = p*a.numerator**2//a.denominator**2
    return Q(out,unit)

def loglo(x):
    assert x>=1
    k = 0
    while x>2:
        x /= 2
        k += 1
    return k*smalllog(Q(2))+smalllog(x)

def main():
    global lam, rhs
    rows = Path(__file__).with_name('multipliers.txt').read_text().splitlines()
    for row in rows:
        tag,*fields = row.split()
        data = list(map(int,fields))
        y = Q(data.pop(),10**9) if tag=='deg' else None
        w = Q(data.pop(),10**16)
        assert w>=0
        if tag=='1':
            h[1] += w
            rhs += w*loglo(Q(2))/2
        elif tag=='lm':
            lam -= w
            rhs -= w*Q('.165')
        elif tag=='sp':
            assert data==[5]
            h[3] += w
            g[3] -= w
            lam -= w
            rhs -= w*Q('.133')
        elif tag=='deg':
            i, = data
            assert 2<=i<=n and y>0
            for k in range(1,i+1):
                h[k] += w*(k+1)
                if k>=4:
                    b[k] += w
            h[2] += w
            if i==2:
                rhs -= w*Q('.0984')
            else:
                lam += w
            # Tangent to L at log(1+1/y)
            h[i] += w*2*y
            rhs += w*(loglo(1+y)+y*loglo(1+1/y))
        elif tag=='sup':
            i,s,t = data
            assert 4<=i<=n and i+1<=s<=2*i and t in (0,1)
            b[i] -= w
            h[i] += w*(s-i-1)
            g[i] -= w*(s-i-1)
            for k in range(3,i):
                g[k] += w
            for j in ([s-3] if t else [s//2-1,(s+1)//2-1]):
                assert j<=n
                for k in range(3,j+1):
                    g[k] -= w*Q(1,2)
        elif tag=='dec':
            i, = data
            assert 3<=i<n
            g[i] += w
            g[i+1] -= w
        else:
            assert tag=='cap'
            i, = data
            assert 3<=i<=n
            h[i] += w
            g[i] -= w
    
    # Since 0 <= g_i <= h_i, b_i <= G_{i-1} <= sum h and lambda <= .165,
    # the left side is at most factor * sum h + max(0,lam)*.165.
    factor = max(a+max(0,u) for a,u in zip(h,g))+sum(max(0,v) for v in b)
    assert factor>0
    bound = (rhs-max(0,lam)*Q('.165'))/factor
    assert bound>0
    low = sum(bound**i/factorial(i) for i in range(24))
    print(len(rows),'nonnegative multipliers checked.')
    print('Lower bound for W(infinity), rounded down in units of 10^-8:',int(bound*10**8))
    print('Lower bound for the base, rounded down in units of 10^-8:',int(low*10**8))
    assert low>Q('2.503894')

if __name__ == "__main__":
    main()
