"""Deterministic direct checks of the impulse, energy coefficients and finite dependence."""
from math import cos,sin,exp,sqrt,pi,fsum
from cmath import exp as cexp
from random import Random
I,J=1.36,0.78
rng=Random(358281)

def grad(theta):
    return [J*(sin(x-theta[i-1])+sin(x-theta[(i+1)%len(theta)])) for i,x in enumerate(theta)]

def step(theta,p,T):
    th=[x+T*y/I for x,y in zip(theta,p)]
    return th,[x-T*y for x,y in zip(p,grad(th))]

def check_cones():
    count=0
    for l in [1,2,3,6,15,36,73]:
        theta=[rng.uniform(-pi,pi) for _ in range(l)]
        p=[rng.gauss(0,1) for _ in range(l)]
        for n in [1,2,3,7,10]:
            a,b=theta,p
            for _ in range(n):
                a,b=step(a,b,0.45)
            for center in range(l):
                if 2*n+3>=l:
                    ids=[(center+i-l//2)%l for i in range(l)]
                else:
                    ids=[(center+i)%l for i in range(-n-1,n+2)]
                u,v=[theta[k] for k in ids],[p[k] for k in ids]
                for _ in range(n):
                    u,v=step(u,v,0.45)
                j=len(ids)//2
                assert a[center]==u[j] and b[center]==v[j]
                count+=1
    print('finite ring equality checks',count)

def corrected():
    worst=0.0
    count=0
    for q in [4,6,8,10]:
        s=3*q
        def df(x):
            return q*x*(x*x+s*s)**(q//2-1)
        for d in [0.0,0.001,-0.003,0.125,-0.2,0.31]:
            for _ in range(40):
                T=0.15
                phi=rng.uniform(-pi,pi)
                x=rng.gauss(1,3)
                y=x-I*d/T
                v=1+0j if not d else 0.5*d*(cos(d/2)/sin(d/2)+1j)
                slope=(df(x)-df(y))/(x-y) if x!=y else q*(x*x+s*s)**(q//2-2)*(s*s+(q-1)*x*x)
                def corr(a):
                    return -I*J*slope*(v*cexp(1j*a)).real
                first=-T*J*(df(x)-df(y))*sin(phi+d)
                err=abs(corr(phi+d)-corr(phi)+first)/(1+abs(I*J*slope))
                worst=max(worst,err)
                count+=1
    assert worst<5e-14
    print('drift and first impulse cancellations',count,'scaled error < 5e-14')

def energies(th,p,T):
    g=grad(th)
    e=fsum(x*x/(2*I) for x in p)-J*fsum(cos(x-th[i-1]) for i,x in enumerate(th))
    e1=fsum(x*y for x,y in zip(g,p))/(2*I)
    e2=J*fsum(cos(x-th[i-1])*(p[i]-p[i-1])**2 for i,x in enumerate(th))/(12*I**2)
    e2+=fsum(x*x for x in g)/(12*I)
    return [e,e+T*e1,e+T*e1+T*T*e2]

def scaling():
    th=[-0.9,1.72,0.39,-2.5,0.47]
    p=[-0.75,1.11,2.4,-0.7,0.34]
    errs=[]
    for T in [0.04,0.02,0.01,0.005]:
        a=energies(th,p,T)
        b=energies(*step(th,p,T),T)
        errs.append([abs(x-y) for x,y in zip(a,b)])
    for j in range(3):
        ratios=[a[j]/b[j] for a,b in zip(errs,errs[1:])]
        print('order',j,'one-step defect ratios under halving',' '.join('%.4f'%x for x in ratios))
        assert abs(ratios[-1]/2**(j+2)-1)<0.06
    print('limiting targets 4, 8, 16')

if __name__=='__main__':
    assert __debug__
    check_cones()
    corrected()
    scaling()
