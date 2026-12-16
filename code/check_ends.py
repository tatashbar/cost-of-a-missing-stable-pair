"""Verify the table in the partial-end theorem against one or two program logs."""
from pathlib import Path
import sys

def read(path):
    result={}
    for line in Path(path).read_text().splitlines():
        if line.startswith('left='):
            mode=int(line.split('=')[1])
        elif line.strip() and line.split()[0].isdigit():
            t, states, moves, upper, *last=map(int, line.split())
            assert (mode,t) not in result
            result[mode,t]=(states,upper,last)
    assert len(result)==14+12+4*13
    return result

directory=Path(__file__).resolve().parent.parent/'results'
baseline=read(directory/'ends.out')
for path in sys.argv[1:]:
    assert read(path)==baseline, 'different search results'
def at(p):
    v=baseline[p,14][2]
    assert len(v)==8
    return v

a=max(max(baseline[-1,t][2]) for t in range(2,14))
b=[max(at(p)[p:8-p]) for p in range(4)]
c=max(at(p)[8-p] for p in range(1,5))
d=baseline[0,15][1]
bounds=[a,*b,c,d]
assert bounds==[184752,190112,188618,186758,184438,190512,195472]
print('All seven table bounds agree:',*bounds)
