"""Independent finite Fourier checks for the common loaded profile.
All nonconstant coefficients here are real and even. No FFT or circular wrap.
Python 3.9+, standard library.
"""
from fractions import Fraction as F
from itertools import product
if not __debug__:raise RuntimeError("Assertions required")
O=(0,0)
zero=(F(0),)*4
I=(F(1),F(0),F(0),F(1))
def add(k,l):return tuple(a+b for a,b in zip(k,l))
def mul(a,b):
    return (a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],
            a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3])
def inner(a,b):return sum(x*y for x,y in zip(a,b))
def scale(s,a):return tuple(s*x for x in a)
def cof(a):return (a[3],-a[2],-a[1],a[0])
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def outer(a,b):return tuple(x*y for x in a for y in b)
def perp(n):return (-n[1],n[0])
def proj(k,S):
    if k==O:return zero
    H=outer(perp(k),k)
    return scale(F(inner(S,H),inner(H,H)),H)
def put(d,k,v):d[k]=plus(d.get(k,zero),v)
def biform(J,T):return sum(inner(v,T.get(k,zero)) for k,v in J.items())
def stiffness(J,A,p):
    d={}
    for k,H in J.items():
        for m,R in A.items():put(d,add(k,m),mul(H,R))
        for m,P in p.items():put(d,add(k,m),scale(-P,cof(H)))
    return d
def projection(V):return {k:proj(k,T) for k,T in V.items()}
def hessian(J,A,p):
    # Recover the second difference of the original constrained energy at I.
    def value(s):
        field={k:scale(s,v) for k,v in J.items()}
        put(field,O,I)
        total=0
        for k,X in field.items():
            for m,Y in field.items():
                W=(-k[0]-m[0],-k[1]-m[1])
                total+=inner(mul(X,A.get(W,zero)),Y)/2
                total-=p.get(W,0)*(X[0]*Y[3]-X[1]*Y[2])
        return total
    plusval,minusval=value(1),value(-1)
    assert plusval==minusval
    return plusval+minusval-2*value(0)

def gradients(n,t):
    d={}
    for x,y in product(range(-2,3),repeat=2):
        if (x,y)==O:continue
        k=(x*n,y*n)
        c=F((t+1)*x*x+t*x*y+3*y*y-2*t,1+x*x+y*y)
        d[k]=scale(c,outer((-y,x),(x,y)))
    assert d==projection(d)
    return d
def block(n):
    # Replace the sine in the example by a cosine, keeping the same gap.
    A={O:scale(4,I)}
    p={O:F(2)}
    for h in (-n,n):
        A[(0,h)]=(F(1,2),0,0,0)
        A[(h,0)]=(0,0,0,F(1,2))
        A[(h,h)]=scale(F(1,2),I)
        p[(h,h)]=F(1,2)
    assert all(t==zero for t in projection(A).values())
    J,L=gradients(n,1),gradients(n,5)
    R=projection(stiffness(J,A,p))
    S=projection(stiffness(L,A,p))
    assert biform(L,R)==biform(J,S)
    assert biform(J,R)==hessian(J,A,p)
    assert biform(J,R)>=2*biform(J,J)>0
    p[O]+=F(98,3)
    assert projection(stiffness(J,A,p))==R
    # Shift the input into a nontrivial residue class when n>1.
    k=(2*n+1,n-3)
    T=projection(stiffness({k:outer(perp(k),k)},A,p))
    assert all((i-k[0])%n==(j-k[1])%n==0 for i,j in T)
    return biform(J,R)/biform(J,J)
ratios=[block(n) for n in (1,2,7,97,1000003)]
assert len(set(ratios))==1
print('Balanced profile, symmetric form, Hessian and pressure gauge passed')
print('Residue support and scaled tests passed at N=1,2,7,97,1000003')
print('One rational Rayleigh quotient at all five scales',ratios[0])
