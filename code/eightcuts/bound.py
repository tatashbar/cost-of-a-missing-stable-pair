"""Arithmetic of the bound for antichains of eight events through sibling blocks (at most 55 gates).

Checks the local inequalities used in the proof of the proposition on sibling blocks and evaluates
max over t of max(1 + 31 t, 1 + 34 t - 118) + 26 (z - t), the bound after restoring deleted gates.
No external dependencies.
"""
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError('Enable assertions.')


def terms(k, internal_pairs, internal_triples, incident):
    # Four times the saving on the baseline 1+34z, including the frame loss.
    return 4*(8+30*k-internal_pairs-internal_triples)-5*incident


def check():
    assert max(prod(a)-3*sum(a) for a in product((1,2),repeat=4))==-8
    for d in range(2,5):
        for b in product((1,2),repeat=d):
            charge=(8-5 if d==2 else 2**(4-d))*prod(b)
            assert charge<=3*sum(b)
    triples=[(a,b,c) for a,b,c in product(range(6),repeat=3) if a+b+c==5]
    assert max(a*b+a*c+b*c for a,b,c in triples)==8
    assert max(a*b*c for a,b,c in triples)==4
    loss=min(terms(4,6,4,0),terms(5,8,4,16))
    assert loss==472
    def upper(z):
        return max(max(1+31*t,1+34*t-loss//4)+26*(z-t) for t in range(z+1))
    values=[upper(z) for z in range(56)]
    assert values==[max(1+31*z,1+34*z-118) for z in range(56)]
    assert max(values)==values[55]==1753
    print('Maximum through 55 gates',max(values))


if __name__=='__main__':
    check()
