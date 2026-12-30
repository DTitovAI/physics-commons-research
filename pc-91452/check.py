"""Numerical diagnostic for the three-turn action at unit scaled duration.
Python 3 standard library. Run without -O. No extrapolated values enter the proof.
"""
from math import sin, cos, sqrt, fsum, pi, asin

def quad(f, lo, hi, n):
    # Composite Simpson, after removing both endpoint singularities.
    assert n % 2 == 0
    step=(hi-lo)/n
    vec=[f(lo+j*step) for j in range(n+1)]
    return [step/3*fsum(v*(1 if j in (0,n) else 2+2*(j%2))
                         for j,v in enumerate(col)) for col in zip(*vec)]

def turns(H,rho):
    h,lam,B=H
    assert h > abs(B) and 0 < lam < 1
    def q(x):
        return (1+rho*x*x)*(h+lam*x)**2-(x+B)**2
    # Bracket the inner pair by locating the first negative values in
    # each direction. This search is only for the test points below.
    def zero(s):
        hi=h/32
        for j in range(2000):
            if q(s*hi)<0:
                break
            hi*=1.02
        else:
            raise ValueError("outside diagnostic root bracket")
        lo=0
        for _ in range(60):
            m=(lo+hi)/2
            if q(s*m)>0:
                lo=m
            else:
                hi=m
        return (lo+hi)/2
    return zero(-1),zero(1)

def evaluate(H,rho,n=160,second=False):
    h,lam,B=H
    a,b=turns(H,rho)
    center,half=(b-a)/2,(b+a)/2
    s0=-center/half
    cut=asin(s0)
    # Q = (x+a)(b-x) (c0+c1 x+c2 x^2).
    c2=-rho*lam*lam
    c1=(b-a)*c2-2*rho*h*lam
    c0=(b-a)*c1+a*b*c2-(rho*h*h+lam*lam-1)
    def point(t):
        x=center+half*t
        l=x+B
        r=h+lam*x
        g=1+rho*x*x
        c=c0+x*(c1+c2*x)
        assert r>0 and c>0
        return x,l,r,g,c
    def sample(angle):
        t=sin(angle)
        x,l,r,g,c=point(t)
        ret=[z/sqrt(c) for z in (r,x*r,-l/g)]
        if second:
            p=[l,x*l,-r]
            dp=[1,x+l,-lam]
            dc=c1+2*c2*x
            for i in range(3):
                for j in range(3):
                    # Integration by parts in t with primitive t/sqrt(1-t^2)
                    ret.append(t*(dp[i]*p[j]+p[i]*dp[j]-1.5*dc*p[i]*p[j]/c)
                               /(half*c**1.5))
        return ret
    left=quad(sample,-pi/2,cut,n)
    right=quad(sample,cut,pi/2,n)
    ans=[4*u+2*v for u,v in zip(left,right)]
    if not second:
        return ans
    z=point(s0)
    jump=2*s0/sqrt(1-s0*s0)/(half*half*z[4]**1.5)
    p0=[B,0,-h]
    A=[[ans[3+3*i+j]-jump*p0[i]*p0[j] for j in range(3)] for i in range(3)]
    return ans[:3],A

def linear(A,b):
    T=[row[:]+[r] for row,r in zip(A,b)]
    for i in range(3):
        k=max(range(i,3),key=lambda j:abs(T[j][i]))
        T[i],T[k]=T[k],T[i]
        T[i]=[x/T[i][i] for x in T[i]]
        for j in range(3):
            if j!=i:
                T[j]=[x-T[j][i]*y for x,y in zip(T[j],T[i])]
    return tuple(row[3] for row in T)

def residual(G):
    return 1-G[0],-G[1],-G[2]

def root(H,rho,n):
    for _ in range(18):
        G,A=evaluate(H,rho,n,True)
        e=residual(G)
        if max(map(abs,e))<1e-12:
            return H,A
        dh=linear(A,e)
        H=tuple(a+b for a,b in zip(H,dh))
    raise ArithmeticError("no convergence")

def check(H,rho):
    H,A=root(H,rho,1024)
    # Independent derivative: perturb the endpoints too, without using Fp.
    rel=0
    for j in range(3):
        eps=1e-6*abs(H[j])
        def pert(x):
            a=list(H)
            a[j]+=x
            return evaluate(a,rho,1024)
        plus,minus=pert(eps),pert(-eps)
        for i in range(3):
            d=(plus[i]-minus[i])/(2*eps)
            rel=max(rel,abs(d-A[i][j])/(1+abs(A[i][j])))
    det=fsum(A[0][i]*(A[1][(i+1)%3]*A[2][(i+2)%3]-
                      A[1][(i+2)%3]*A[2][(i+1)%3]) for i in range(3))
    # Negative determinant and positive trace or entry on the diagonal
    # give the expected inertia for a real symmetric 3x3 matrix.
    err=max(map(abs,residual(evaluate(H,rho,2048))))
    print("S=%5.2f  h=%.8f  lambda=%.8f  B=%.8f   det=% .4e"%
          (sqrt(rho),*H,det))
    print("  scaled derivative discrepancy < 1e-5, doubled-grid error < 1e-7"
          if rel<1e-5 and err<1e-7 else ("  errors: %g %g"%(rel,err)))
    assert rel<1e-5 and err<1e-7 and det<0 and max(A[i][i] for i in range(3))>0
    return H

def main():
    H=(.109,.216,.012)
    targets={0,1,4,8,16,24,32,48,64}
    for k in range(max(targets)+1):
        rho=(k/4)**2
        H,_=root(H,rho,160)
        if k in targets:
            H=check(H,rho)
    print("All tests passed. The analytic continuation argument is in proof.md.")

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
