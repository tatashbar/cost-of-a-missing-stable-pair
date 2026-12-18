"""Integer/rational certificate verification. No numerical LP solver required."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from model import *
from collections import defaultdict
import json
assert __debug__
SCALE=10**17
def bound(key):
    if key[0] in ('flow','ep'):return 480
    if key[0] in ('a','pen'):return 240**2
    return upper_bound(key)
def verify(m):
    R=model(m)
    weights=json.loads((here/f'q{m}.json').read_text())
    total=defaultdict(F)
    total.update(objective()*SCALE)
    for label,price in weights:
        assert type(price)==int and (price>=0 or label[0]=='eq')
        for x,c in R.pop(tuple(label)).items():total[x]+=c*price
    fixed=total.pop((),0)+2*m*total.pop((0,),0)
    residual=sum(c*bound(x)for x,c in total.items()if c>0)
    ceiling=(fixed+residual)//SCALE
    print(m,'terms',len(weights),'fixed',fixed,'residual',residual,'triples',ceiling,flush=True)
    return ceiling
if __name__=='__main__':
    for m in list(map(int,sys.argv[1:])) or range(117,121):verify(m)
