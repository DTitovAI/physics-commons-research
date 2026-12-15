"""Polynomial verification of the crossed-tree piece condition, using integers only."""
from flint import fmpz_mpoly_ctx
from itertools import permutations
from math import prod
if not __debug__:raise SystemExit("assertions required")
C=fmpz_mpoly_ctx.get("a b c d t".split())
a,b,c,d,t=C.gens()
def det(S):
    n=len(S)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))*
               prod(S[i][p[i]] for i in range(n)) for p in permutations(range(n)))
def matrix(a,b,c,d,t):
    A=1+a+c
    B=1+b+d
    W=a*b*c*d
    S=[[a*c*A*(B+t)**2,-a*c*d*t*(B+t),-a*b*c*t*(B+t),0],
       [0,a*d*t*(a*d+(a+d+1)*(1+t)),-W*t,-a*b*d*t*(A+t)],
       [0,0,b*c*t*(b*c+(b+c+1)*(1+t)),-b*c*d*t*(A+t)],
       [0,0,0,b*d*B*(A+t)**2]]
    return [[S[min(i,j)][max(i,j)] for j in range(4)] for i in range(4)]
def positive(name,p):
    lo=min(p.coeffs())
    assert lo>0
    print(name,len(p),"terms, minimum nonzero coefficient",lo)
def substitute(p,i):
    # Opposite order, or same order with b-a >= d-c >= 0.
    if i==0:return p.compose(a,a+b,c+d,d,t)
    U=c*(c+1)
    T=d*((c+1)*(1+d)+t*(2*c+d+1))
    q=p.compose(a,a+d+b,c,c+d,t)
    n=p.degrees()[1]
    assert q.degrees()[1]==n
    if i==1:P,R=T+b,U
    else:P,R=T*b,U*(1+b)
    # Replace the extra second-spoke increment b by P/R and clear R^n.
    v=[{} for j in range(n+1)]
    for (w,j,x,y,z),coef in q.to_dict().items():v[j][w,0,x,y,z]=coef
    return sum(C.from_dict(part)*P**j*R**(n-j) for j,part in enumerate(v) if part)
def main():
    A=1+a+c
    B=1+b+d
    D=A*B+t*(A+B-1)
    W=a*b*c*d
    S=matrix(a,b,c,d,t)
    for i in range(1,5):
        positive("leading minor "+str(i),det([row[:i] for row in S[:i]]))
    L=det(S)
    Q=-det([r+[1] for r in S]+[[1,1,1,1,0]])
    # Cancel one common positive factor.
    c0=W*t*D
    L1=L//c0
    Q1=Q//c0
    assert L==L1*c0 and Q==Q1*c0
    L,Q=L1,Q1
    positive("L",L)
    positive("Q",Q)
    K=2*W*t*(A+t)*(B+t)
    h=-W*t
    r,s,u,v=a*c*(B+t),a*d*t,b*c*t,b*d*(A+t)
    m=r+s+u+v
    gx=a*b*d*t*(a+t+1)+a*b*c*t*(b+t+1)+W*t
    gy=b*c*d*t*(c+t+1)+a*c*d*t*(d+t+1)+W*t
    X=(r+s)*(u+v)*D-m*gx
    Y=(r+u)*(s+v)*D-m*gy
    positive("X",X)
    positive("Y",Y)
    E=m*K+h**2
    F=X*Y*Q+(D+m)*m**3*L-(D+m)*m*E*Q
    J=(D+2*m)*m*L-E*Q
    assert [p.degrees()[1] for p in (F,J,L)]==[10,7,4]
    for i in range(3):
        f,j,l=[substitute(p,i) for p in (F,J,L)]
        neg=C.from_dict({x:-v for x,v in j.to_dict().items() if v<0})
        delta=4*f*l-neg*neg
        print("chart",i,"negative terms of the linear coefficient",len(neg))
        pos=(1,0,0,1,1) if i==0 else (1,0,1,0,1)
        for name,z in [("constant",f),("quadratic",l),("4FL - N^2",delta)]:
            positive(name,z)
            assert z(*pos)>0 # includes zero increments
        del delta
if __name__=='__main__':main()
