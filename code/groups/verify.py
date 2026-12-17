"""Elementary exact checks for Appendix "Markets of four-person groups": local XOR cells, the modified cell,
the cycle inequalities for 2 <= a <= 100, and 10^m X_m(1.68) = I_{4m}, D_{4m} for m = 1, 2, 4, 8. Python 3.9+."""
from fractions import Fraction as Q
from itertools import permutations, combinations
from collections import Counter
if not __debug__:
    raise SystemExit('Run with assertions enabled')

def cell(short, altered=False, women=False):
    # Enumerate injections from short list; omitted long participants prefer all.
    assert not (women and altered)
    def sr(i,j):
        return (3 if women else 0) ^ i ^ j
    def lr(j,i):
        z=(0 if women else 3) ^ i ^ j
        if altered and j<2 and z<2:
            return z^1
        return z
    for out in permutations(range(4),len(short)):
        partners=dict(zip(out,short))
        if all(sr(i,w)>=sr(i,j) or
               (w in partners and lr(w,partners[w])<lr(w,i))
               for i,j in zip(short,out) for w in range(4)):
            yield out

for modified,women in ((False,False),(False,True),(True,False)):
    for j in range(1,5):
        for inp in combinations(range(4),j):
            a=list(cell(inp,modified,women))
            count={1:1,2:1+int(inp in ((0,1),(2,3))),3:2,4:8 if modified else 10}[j]
            assert len(a)==count
            assert all(set(y)=={i^(3 if women else 0) for i in inp} for y in a)
            support=set(pair for y in a for pair in zip(inp,y))
            if modified:
                assert support.isdisjoint({(3,0),(2,1)})
            if j==4:
                assert len(support)==16-2*modified
print('Local XOR cells and terminal modification verified')
for a in range(2,101):
    assert 4**a+6*2**a-4*3**a-3>=1
    assert (2**a-1)**2>=4*(3**a-2*2**a)
    if a>=6:
        assert (2**a-1)**2>=4*3**a
print('Cycle inequalities verified for a = 2 through 100')
I={1:1,2:2}
D={1:1,2:1}
x=Q(42,25)
for n in (4,8,16,32,64,128):
    I[n]=3*I[n//2]**2-2*I[n//4]**4
    D[n]=I[n//2]*D[n//2]
    print(n,I[n],D[n],I[n]-D[n])
X={1:1,2:1+x,4:1+6*x+3*x**2,8:1+28*x+114*x**2+100*x**3+25*x**4}
for m in X:
    assert 10**m*X[m]==I[4*m]
assert 10**4*X[2]/5==D[16]
assert 10**8*X[2]*X[4]/5==D[32]
assert D[32]<14*10**8
assert D[16]<10**4

print('PASS')
