"""Two overlapping window bounds for the number of incomparable pairs."""
from counts import C, upper, best, reserve, row

def bound(w,m):
    assert 6<=w<=8 and 0<=m<=120
    U=C(m)
    scores=[]
    for r in (5,6):
        R,T=best(16,w,r,m)
        def line(R,T):
            p=m+r+1-2*T if T>=0 else 0
            return [16*(row(16,d,r)-4*(r==6 and d in (11,13,15))-p*max(0,r-d))
                    +14*r*m-2*R for d in range(16)]
        values=line(R,T)
        U=min(U,upper(values,16,2*m)//64)
        if w==8 and r==6 and T>14:
            values=line(reserve(16,w,r,14),14)
        scores.append(values)
    mixed=[2*x+3*y for x,y in zip(*scores)]
    return min(U,upper(mixed,16,2*m)//320)

if __name__=='__main__':
    for w in (6,7,8):
        values=[bound(w,m) for m in range(121)]
        print(w,max(values),values[50::10])
