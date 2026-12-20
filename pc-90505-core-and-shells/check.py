"""Exact identities in the two support calculations. Python standard library."""
from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path
paper=Path("proof.md").read_text()

def fall(k,n):
    return prod(k-i for i in range(n))

def coeff(roots):
    a=[F(1)]
    for r in roots:
        b=[F(0)]*(len(a)+1)
        for i,c in enumerate(a):
            b[i]-=r*c
            b[i+1]+=c
        a=b
    return a

for d,top in [(5,F(3,2)),(6,F(4,3))]:
    s=d-6
    # Radial Laplacian applied to K, then again to its first Laplacian
    first=F(s+2-d)
    second=first*(-s-2)*(d-4-s)
    A,B=-first/(2*d),second/(8*d*(d+2))
    flux=second*(d-2)
    threshold=(2*A-4*B)/(A-B)
    assert threshold=={5:F(24,13),6:F(12,7)}[d]
    assert top<threshold
    def jump(j):
        base=-fall(1,j) if d==5 else ((-1)**j*factorial(j-1) if j else 0)
        const=-int(d==5 and j==0)
        return (base-A*fall(-s-2,j)+B*fall(-s-4,j)
                -const+A*fall(2,j)-B*fall(4,j))
    jumps=[jump(j) for j in range(6)]
    assert jumps==[0]*5+[-flux]
    r=[F(i)+F(d-6,2) for i in (0,2,4,2-d,4-d,6-d)]
    poly=coeff(r)
    assert poly[1]==poly[3]==poly[5]==0
    assert max(abs(x) for x in r)==F(d+2,2)
    S,C=-poly[4],poly[2]
    assert (S,C)=={5:(F(59,4),F(499,16)),6:(F(20),F(64))}[d]
    assert "("+str(S)+","+str(C)+")" in paper
    rr=sorted(r)[3:]
    assert "("+",".join(map(str,rr))+")" in paper
    beta=top+F(d-6,2)
    assert S>5*beta**2
    assert 12*beta**2-4*S<0
    ob=6*beta**4-4*S*beta**2+2*C
    assert ob>0
    shifted=coeff([x-beta for x in r])
    assert shifted[0]>0
    assert (shifted[1],-shifted[3],shifted[5])==(beta*ob,4*beta*(S-5*beta**2),6*beta)
    print("d",d,"threshold",threshold,"fifth jump",jumps[-1],"P'(beta)/beta minimum",ob)
    if d==5:
        assert 1+A-B==F(48,35)
        assert -1+F(2,3)*(1+A-B)==-F(3,35)
print("Kernel matching, flux and polynomial sign checks passed.")
