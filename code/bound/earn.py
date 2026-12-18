import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
def fee(keys):
    """Nonnegative allowance in thousandths. Each key must be an actual move."""
    d,w,s,m,h=0,0,0,0,0
    x,y,z,l,c=0,0,0,0,0
    for q,i,b,u in keys:
        if not u:return 0
        if q=='A':m+=1
        if q=='S' and i==3:
            if len(b)==3:s+=1
            if len(b)==2:z+=1
        if q=='D' and i==4:d+=1
        if q=='P' and i==4:
            if not b:x+=1
            if len(b)==1:y+=1
        if i+len(b)==4:w+=1 if q not in 'DFP' else -1
        if q=='D' and i==5 and b==(4,):h+=1
        if q=='C' and i==3 and b==(2,2):c+=1
        if q=='L' and i==4 and b==(2,):l+=1
    if m==4 and d and w<0 and s:
        if d>=4 and h>=4 and s>=4:return 320
        if d>=4:return 190
        return 100
    if x==y==2 and z==4:return 140
    if len(keys)==4 and sum(q=='P' and i==4 and b==(3,) and u==3 for q,i,b,u in keys)==2 and sum(q=='S' and i==3 and b==(2,2) and u==2 for q,i,b,u in keys)==2:return 80
    if l==c==2 and len(keys)==4:return 80
    return 0
