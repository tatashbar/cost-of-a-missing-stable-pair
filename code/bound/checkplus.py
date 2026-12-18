"""Extra payments in the four-key CFFP case and in the two-S case."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from linkcheck import Q,u,v,h,pairs,H,J,opposite,demand,extra,up,down
if not __debug__:raise RuntimeError
def test_pair(p,c,d,A,B,w):
    r,C,D=down(-p),up(-c),up(-d)
    def rec(x,y,k):
        if A*x>=w:return
        X,Y=up(y),up((w-A*x)/B)
        if max(C*X,D*Y)<1 and r*(1-C*X)*(1-D*Y)>=(X-1)*(Y-1):return
        assert k<18,(p,c,d,A,B,w,x,y)
        rec(x,(x+y)/2,k+1)
        rec((x+y)/2,y,k+1)
    rec(Q(0),Q('.6'),0)
def peer():
    assert h-u[0]>=Q('.206') and h-u[1]>=Q('.257')
    assert (v[0]-u[1])/2>=Q('.025')
    assert Q('.34658')+3*u[0]<Q('.767') and 3*u[0]+u[1]<=Q('.509')
    for i in pairs:
        assert demand(i)+sum(extra[a] for a in i)+2*Q('.0075')<=Q('.38')
    test_pair(Q('.767'),Q('.206'),Q('.206'),4,2,Q('.24'))
    for d,j in [('.231','.047'),('.282','0')]:
        test_pair(Q('.509'),Q('.206'),Q(d),4,Q(11,4),Q('.38')+Q('.24')-Q(j))
def cffp(i,p,n):
    # i is the linked output at A, p its parent output, n the terminal flag at B.
    q=opposite(i)
    if p[1]==4:
        J0=J(*i)
        if p[0]<=2:
            assert J(*p)>=Q('.04')
            J0+=Q('.04')
        elif p[0]==3:
            assert J(*p)>=Q('.005')
            J0+=Q('.005')
    else:
        a,b,c,d=sorted(i+p)
        J0=J(a,d)+J(b,c)
        H0,K0=[sum(v[z] for z in pair)/2 for pair in (p,i)]
        U=u[0]+sum(u[z-1] for z in p)/2
        x=up(Q('.34658')-H0)*(1-down(-U))/(1-up(-U-H0-K0))
        J0+=max(0,2*(1-x)/(1+x))
    inc=sum(extra[a] for a in i)+Q('.0075')*(2-i.count(0))
    w=demand(i)+(inc if not n else 0)-Q('.10')*n-J0+Q('.060')
    prob=H(i)+H(q)+H(p)+(Q('.34658') if n else u[0])
    gain=(v[0]-u[p[0]])/2
    test_pair(prob,h-H(q),h-H(i)+gain,Q(11,4),Q(5,4),w)
def check():
    peer()
    for i in pairs:
        for p in pairs:
            if 0 not in p:
                for n in (0,1):cffp(i,p,n)
    print('Checked three peer cases and 280 linked cases with an exceptional event.')
if __name__=='__main__':check()
