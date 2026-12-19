"""Independent local checks in the unreduced ray equations. Standard library only."""
from fractions import Fraction as F
from pathlib import Path
import json
from math import ceil

def inverse_bound(J):
    n=len(J)
    A=[list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(J)]
    for j in range(n):
        k=next(i for i in range(j,n) if A[i][j])
        A[j],A[k]=A[k],A[j]
        A[j]=[x/A[j][j] for x in A[j]]
        for i in range(n):
            if i!=j:
                A[i]=[x-A[i][j]*y for x,y in zip(A[i],A[j])]
    return max(sum(map(abs,row[n:])) for row in A)

def certificate(z,K,lenses,rad,eta,weak):
    # Real infinity norm. K is the linear ray coupling at the reference limit.
    h=len(K)
    assert len(z)==2*h
    J=[[F(K[i//2][j//2] if i%2==j%2 else 0) for j in range(2*h)] for i in range(2*h)]
    res=[sum(u*t for u,t in zip(row,z)) for row in J]
    lip=F(0)
    for i,lens in enumerate(lenses):
        j=2*i
        level=F(0)
        for a,m in lens:
            x,y=z[j]-a,z[j+1]
            low=max(abs(x),abs(y))-rad
            assert low>0
            level+=4*m/low**3
            d=x*x+y*y
            res[j]-=m*x/d
            res[j+1]-=m*y/d
            s=m*(x*x-y*y)/d**2
            t=2*m*x*y/d**2
            J[j][j]+=s
            J[j+1][j+1]-=s
            J[j][j+1]+=t
            J[j+1][j]+=t
        lip=max(lip,level)
    err=max(map(abs,res))
    if weak:
        err+=eta*max(abs(z[2*i+l]-z[2*i+l-2]) for i in weak for l in range(2))
    ratio=inverse_bound(J)*(err/rad+lip*rad+2*eta)
    assert ratio<1, (float(ratio),float(err),float(lip))
    return ratio

def test(key,rows,K,lenses,rad,eta,weak,expected):
    assert len(rows)==expected
    bound=0
    for i,z in enumerate(rows):
        for u in rows[:i]:
            assert max(abs(a-b) for a,b in zip(z,u))>2*rad*10**24
        x=[F(j,10**24) for j in z]
        b=certificate(x,K,lenses,rad,eta,weak)
        bound=max(bound,ceil(10**6*b))
    print(key,expected,"disjoint boxes, radius",rad,"eta",eta,"ratio <=",bound,"/ 1000000")

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    data=json.loads(Path(__file__).with_name("centers.json").read_text())
    a,e,m,n=F(59,25),F(205,59),F(33),F(21,5)
    first=[(a,m),(a*e,n)]
    second=[(F(1),m),(e,n)]

    test("H",data["H"],[[1,-1],[-1,a*a]],[first,second],F(1,10**11),F(0),[],31)
    for k in ["5.84","7","7.7"]:
        a,e,m,n=F(5,2),F(5),F(431,5),F(k)
        test(k,data[k],[[1,-1],[-1,a*a]],[[(a,m),(a*e,n)],[(1,m),(e,n)]],
             F(1,10**11),F(0),[],31)
