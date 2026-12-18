"""Verify all size-240 survivors and their induced size-16 histories."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling module overlap.py
from overlap import *


def check():
    h=list(trees())
    raw=Path('exceptions.txt').read_text().splitlines()
    assert len(raw)==24
    labels=list(trees(True))
    for line in raw:
        c,j,*w=map(int,line.split())
        assert (c,j,len(w))==(54,240,27)
        assert sum(w[0:4])==255 and sum(w[4:8])==255
        assert all(d.bit_count()==2 for d in w)
        # Two first layers are disjoint perfect matchings on each of
        # two quartets. The short third layer has an entire untouched
        # pair of wires within one of those quartets.
        for lo,hi in [(0,4),(4,8),(8,11),(11,15),(15,19),(19,23),(23,27)]:
            assert sum(w[lo:hi])==sum(set(1<<i for u in w[lo:hi] for i in bits(u)))
            if hi-lo==4:assert sum(w[lo:hi])==255
        assert not set(w[:4]) & set(w[4:8])
        left=1
        for _ in range(4):
            for d in w[:8]:
                if left&d:left|=d
        assert left.bit_count()==4
        parts=[left,255-left]
        assert all(any(d&part==d for part in parts) for d in w[:11])
        assert sorted(sum(d&part==d for d in w[8:11]) for part in parts)==[1,2]
        a=table(w)
        assert a[-1]==240
        index,=[i for i,b in enumerate(h) if b[:-1]==a[:-1]]
        p=labels[index]
        v=[sum(1<<p[i] for i in bits(d)) for d in xor(8)]
        assert table(v)==h[index]
        z=w+[u<<8 for u in v]+[257<<i for i in range(8)]+v+[u<<8 for u in v]
        test=exposures(z)
        assert test==(187968,4288,1608),test
    print('Exceptional records, size, minimum swap and cover exposures',len(raw),*test)
    print('Connected cover graph and first two layers verified')

if __name__=='__main__':check()
