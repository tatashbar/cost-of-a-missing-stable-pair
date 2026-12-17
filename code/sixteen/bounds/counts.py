"""Shared functions for the line-length and shortfall calculations."""
from functools import cache
from reserve import overshoot

def C(n):
    return n*(n-1)//2


@cache
def reserve(n,w,r,t):
    return n*r*t-n*r*(r+1)//2-2*overshoot(n,w,t)


@cache
def best(n,w,r,m):
    # When no positive reserve is available use a zero penalty too.
    return max([(0,-1)]+[(reserve(n,w,r,t),t)
                         for t in range(min(m//2,2*n)+1)
                         if reserve(n,w,r,t)>0])


def joint(s):
    return (s-1)*(s-2)+2


def row(n,d,r):
    s=n-r-2
    pairs,odd=divmod(max(d-r,0),2)
    base=pairs*joint(s)+odd*C(s)
    return base


def upper(values,lines,total):
    # Max-plus recurrence over exact designated line lengths.
    unreachable=None
    v=[0]+[unreachable]*total
    for i in range(lines):
        u=[unreachable]*(total+1)
        for j,y in enumerate(v):
            if y is None:continue
            for d,a in enumerate(values[:total-j+1]):
                b=y+a
                if u[j+d] is None or b>u[j+d]:u[j+d]=b
        v=u
    assert v[total] is not None
    return v[total]


