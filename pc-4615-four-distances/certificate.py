"""Exact-arithmetic certificate for the four radii (standard Python 3).
The roots used to find the design are not used to verify the result.
"""
from fractions import Fraction as F
from math import factorial,comb
from itertools import permutations
if not __debug__: raise SystemExit("Run Python with assertions enabled")
R=[F(1),F('1.62522147'),F('2.56004138'),F(3)]
S=[1,2,3,4]
def coeff(n):
    a=[F(1)]
    for i in range(n):a.append(-a[-1]/(2*(i+1)*(2*i+7)))
    return a

def det(A):
    n=len(A)
    v=F(0)
    for p in permutations(range(n)):
        m=F(1)
        for i,k in enumerate(p):
            m*=A[i][k]
            for l in p[:i]:
                if l>k:m=-m
        v+=m
    return v
def solve(A,b):
    d=det(A)
    return [det([[b[i] if k==j else a for k,a in enumerate(row)] for i,row in enumerate(A)])/d
            for j in range(len(b))]
def horner(a,x):
    p=0
    for t in reversed(a):p=p*x+t
    return p
def Bernstein(a,l,r):
    # power basis in u after t=l+(r-l)*u
    n=len(a)-1
    b=[sum(a[j]*comb(j,k)*l**(j-k) for j in range(k,n+1))*(r-l)**k for k in range(n+1)]
    return [sum(b[k]*F(comb(j,k),comb(n,k)) for k in range(j+1)) for j in range(n+1)]
def check_poly(ctrl,lim,depth=0):
    if max(map(abs,ctrl))<=lim: return (1,depth)
    assert depth<36
    left=[];right=[]
    while ctrl:
        left.append(ctrl[0]);right.append(ctrl[-1])
        ctrl=[(v+w)/2 for v,w in zip(ctrl,ctrl[1:])]
    a,b=check_poly(left,lim,depth+1)
    c,d=check_poly(right[::-1],lim,depth+1)
    return (a+c,max(b,d))
def vector_bound(v,limit,depth=0):
    # Control points are vectors indexed by the four observation radii.
    if max(sum(map(abs,z)) for z in zip(*v))<limit: return (1,depth)
    assert depth<32
    left=[];right=[]
    for col in v:
        x=col
        l=[];r=[]
        while x:
            l.append(x[0]);r.append(x[-1])
            x=[(p+q)/2 for p,q in zip(x,x[1:])]
        left.append(l);right.append(r[::-1])
    a,b=vector_bound(left,limit,depth+1)
    c,d=vector_bound(right,limit,depth+1)
    return (a+c,max(b,d))

def interpolation(a,inv,delta,rho):
    # inv lists columns of the polynomial inverse M0.
    M=[[rounded(x,10**15) for x in row] for row in zip(*inv)]
    n0=max(sum(map(abs,c)) for c in inv)
    rem=abs(a[-1])*40**25
    assert F(40,2*26*57)<1
    # Compare M f0 with A^{-1}f, using the true vector 1-norm <=4.
    err=4*n0*rho/(1-rho)+4*n0*rem+4*(1+rem)*F(2,10**15)
    assert err<F(1,10**12) and rem>=delta
    polys=[[v*sum(x*s**i for x,s in zip(row,S)) for i,v in enumerate(a[:-1])] for row in M]
    for l,r,t in [(0,10,'5.415841181'),(1,9,'1.6747')]:
        ctrl=[Bernstein(p,F(l),F(r)) for p in polys]
        count,depth=vector_bound(ctrl,F(t)-err)
        print('Interpolation norm for r^2 in',l,r,'below',t,'subintervals',count,'max depth',depth)
def as_decimal(q,n=18):
    sign='-' if q<0 else ''
    u=abs(q)*10**n
    i=u.numerator//u.denominator
    return sign+str(i//10**n)+'.'+str(i%10**n).zfill(n)
def rounded(x,scale=10**20):
    return F(round(x*scale),scale)
def show3():
    a=coeff(25)
    # Uniform alternating remainder on [0,36], indexed by k=25
    assert F(36,2*26*57)<1
    delta=abs(a[-1])*36**25
    assert delta < F(1,10**25)
    A=[[horner(a[:-1],s*r*r) for r in R] for s in S]
    w=solve(A,[F(1)]*4)
    inv=[solve(A,[F(int(i==j)) for i in range(4)]) for j in range(4)]
    rho=4*delta*max(sum(map(abs,c)) for c in inv)
    assert rho<F(1,10**19)
    err=rho*sum(map(abs,w))/(1-rho)
    weights=[rounded(x) for x in w]
    error1=err+sum(abs(x-y) for x,y in zip(w,weights))
    assert error1 < F(1,10**17)
    val=sum(map(abs,weights))+error1
    assert val < F('5.415841181')
    print('Radii',*map(str,R))
    print('Weights (L1 error < 1e-17)',*[as_decimal(x,20) for x in weights])
    print('Primal norm < 5.415841181')
    dual=[rounded(x,10**14) for x in solve(list(zip(*A)),[1,-1,1,-1])]
    # Coefficients for sum d_s phi(sqrt(s*t))
    c=[v*sum(y*s**i for y,s in zip(dual,S)) for i,v in enumerate(a[:-1])]
    tol=F(1,10**10)
    count,dep=check_poly(Bernstein(c,F(1),F(9)),1+tol-delta*sum(map(abs,dual)))
    lower=sum(dual)/(1+tol)
    assert lower>F('5.415841178')
    interpolation(a,inv,delta,rho)
    print('Dual coefficients',*[as_decimal(x,14) for x in dual])
    print('Bernstein subintervals',count,'max depth',dep,'dual norm <= 1+1e-10')
    print('Lower bound > 5.415841178')
    # For 1<=n<196 compute the weighted viscosity multiplier, using
    # all integer n, even those not represented by three squares.
    a=coeff(107)
    high=196
    assert 9*high<2*108*(2*107+7)
    delta=abs(a[-1])*(high*9)**107
    assert delta<F(1,10**32)
    bound=high*(error1+sum(map(abs,weights))*delta)
    def score(n):
        return n*sum(w*horner(a[:-1],n*r*r) for w,r in zip(weights,R))
    val={n:score(n) for n in range(1,high)}
    assert min(val.values())-bound>F('-5.5') and max(val.values())+bound<F('11.1')
    # |n phi(r sqrt n)| <= 15/(r^3 sqrt n) (1+3/x+3/x^2)
    tail=F(15,14)*(sum(abs(w)/r**3 for r,w in zip(R,weights))+error1)*(1+F(3,14)+F(3,196))
    assert tail<F('5.5')
    assert max(val[n]/n for n in range(5,high))+bound < F('0.999')
    assert min(val[n]/n for n in range(5,high))-bound > F('-0.112')
    print('For every integer n >= 5, -0.112 < Psi_n < 0.999')
    print('n Psi_n in (-5.5,11.1), tail absolute bound',as_decimal(tail,7),'+ 1e-7')
    print('Largest finite values of n Psi_n near n', max(val,key=val.get),min(val,key=val.get))
    print('All checks passed')
if __name__=='__main__': show3()
