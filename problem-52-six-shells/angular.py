"""Independent checks of orbital ladder identities and a full-shell trace."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check import orbital,construct,sectors,H,F,triangle,isqrt
if not __debug__:raise SystemExit("assertions required")

def cancel(terms):
    # A common radical times rational coefficients for each ladder relation.
    ref=next((r for sign,r in terms if r),None)
    if ref is None:return
    total=F(0)
    for sign,q in terms:
        ratio=q/ref
        z=F(isqrt(ratio.numerator),isqrt(ratio.denominator))
        assert z*z==ratio
        total+=sign*z
    assert total==0

def ladders(l,h,J):
    def coeff(m,p,w,sg=1):
        if abs(m)>l or abs(p)>h or not w:return (1,F(0))
        r,t=orbital(l,m,h,p,J)
        return r*sg,t*w
    hist=[F(0)]*(2*J+1)
    for m in range(-l,l+1):
        for p in range(-h,h+1):
            M=m+p
            if abs(M)<=J:
                hist[M+J]+=coeff(m,p,1)[1]
                cancel([coeff(m,p,1),
                       ((-1)**(l+h-J+1)*orbital(h,p,l,m,J)[0],orbital(h,p,l,m,J)[1])])
            # Lower the vector of projection M+1 to projection M.
            if -J-1<=M<J:
                cancel([coeff(m+1,p,(l+m+1)*(l-m)),
                        coeff(m,p+1,(h+p+1)*(h-p)),
                        coeff(m,p,(J+M+1)*(J-M),-1)])
    assert all(t==1 for t in hist)

def closure(n):
    nv,cost,_,dims,_,U=construct(n)
    d=2*n*n
    a=0
    v=n
    expected=0
    radius=0
    for (J,S,_),lab in sectors(n).items():
        count=(2*J+1)*(2*S+1)
        a+=count*len(lab)
        for i,j in triangle(len(lab)):
            if i==j:
                expected+=cost[v][0]
                radius+=cost[v][1]
            v+=1
    for l in range(n):
        expected+=cost[l][0]
        radius+=cost[l][1]
    assert v==nv and a==d*(d-1)//2
    assert abs(expected-H*U[-1])<=radius
    print("Principal shell",n,"pair dimension",a,"closed determinant trace enclosed")

for l in range(6):
    for h in range(6):
        assert sum(2*J+1 for J in range(abs(l-h),l+h+1))==(2*l+1)*(2*h+1)
        for J in range(abs(l-h),l+h+1):ladders(l,h,J)
print("All orbital lowering, normalization and exchange tests passed through l=5.")
for n in range(1,7):closure(n)
