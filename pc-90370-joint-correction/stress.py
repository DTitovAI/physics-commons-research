"""Finite falsification tests of the algebra. The proof uses check.py only."""
from random import Random
from math import sqrt,pi
from check import F,tangent,floor_sqrt,k
from bisect import bisect_right
rng=Random(37089)
def vec(n):
    r=[complex(rng.gauss(0,1),rng.gauss(0,1)) for _ in range(n)]
    a=sqrt(sum(abs(x)**2 for x in r))
    return [x/a for x in r]
def bar(x):return x.conjugate()
def fields(x):
    a,r,b,s,g,u,v=x
    return bar(g)*a*b+bar(u)*r*b+bar(v)*a*s,g*r*s*bar(u*v)
def diff(x,y):
    a,r,b,s,g,u,v=x
    h,j=y
    return [-bar(h)*r,h*a,-bar(j)*s,j*b,-bar(h)*u-bar(j)*v,h*g,j*g]
N=256
Q=[1-F(N-i,N)**4 for i in range(N+1)]
H=[]
for q in Q[:-1]:
    Z=min(F(101),floor_sqrt(1/(1-q*q)))
    d=min(F(13,2),max(k,floor_sqrt(Z-1)))
    H.append(float(tangent(Z,d)))
Q=list(map(float,Q))
def run(x,y):
    a,r,b,s,g,u,v=x
    h,j=y
    dx=diff(x,y)
    obs=fields(x)
    level=H[min(N-1,bisect_right(Q,abs(obs[0].real))-1)]
    eps=2.**-16
    plus,minus=[fields([z+sign*eps*d for z,d in zip(x,dx)]) for sign in (1,-1)]
    # These are derivatives in the doubled direction, compared with (2).
    z=-r*s*(bar(h*v)+bar(j*u))
    w=r*s*(bar(h*v)*(abs(g)**2-abs(u)**2)+bar(j*u)*(abs(g)**2-abs(v)**2))+g*bar(u*v)*(h*a*s+j*b*r)
    for i,D in enumerate([z,w]):
        assert abs((plus[i]-minus[i])/(2*eps)-D)<5e-8
    lhs=abs((level*z-float(k)*w).real)/2
    c=sum(abs(jj)**2 for jj in [r,s,u,v])/4
    rhs=max(abs(h),abs(j))*(c-(abs(r)-abs(s))**2/5)
    assert lhs<=rhs+1e-12
    return lhs/max(1e-90,rhs)
if __name__=='__main__':
    ratios=[]
    for i in range(20000):
        x=vec(2)+vec(2)+vec(3)
        y=vec(1)+vec(1)
        if i%5==0:y[1]=0
        if i%7==0:x[0:2]=[1,0]
        if i%11==0:x[4:]=[1,0,0]
        ratios.append(run(x,y))
    for i in range(101):
        p=i/100
        for j in range(101):
            t=j/100
            arm=sqrt(t/2)
            ratios.append(run([sqrt(1-p),sqrt(p)]*2+[sqrt(1-t),arm,arm],[1,1]))
    print(len(ratios),'states including zeros and unequal controls, maximum observed ratio',round(max(ratios),6))
    print('first ceiling',pi*(1.5-1/sqrt(2)),'second ceiling',pi*(1.5-1/sqrt(2))+.8*(37*sqrt(3)/54-1.5/sqrt(2)))
