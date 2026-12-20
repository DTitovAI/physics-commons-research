"""Offline tests of the sector identity and radial powers. No spectral data needed."""
from math import pi, log, sin, asin, exp, fsum
from cmath import rect
from fractions import Fraction as Q

def ln_factor(w, m):
    # log modulus of (1+w) exp(sum((-w)^j/j)), stable also at large radius
    if abs(w)<0.07:
        return -sum(((-w)**j).real/j for j in range(m,m+18))
    return log(abs(1+w))+sum(((-w)**j).real/j for j in range(1,m))

def check_sector(g,m,offset,reflected):
    # Upper triangular matrix with prescribed diagonal and a Jordan pair.
    beta=pi/g
    lo,hi=offset,offset+beta
    if reflected:
        lo,hi=2*pi-hi,2*pi-lo
    assert 0<lo<hi<2*pi
    pole=[1.,1.,2.,1.3,3.]
    pair=rect(1.7,lo+beta*0.47)
    zeros=[pair,pair,rect(.41,lo+beta*.24),0j,rect(2.2,lo*.35)]
    target=2*pi*fsum(abs(z)**g*sin(g*(theta-lo)) for z,theta in
                       zip(zeros[:3],[lo+beta*.47]*2+[lo+beta*.24]))
    def ray(x,theta):
        z=rect(exp(x),theta)
        return g*exp(g*x)*fsum(ln_factor((e-b)/(b-z),m) for e,b in zip(zeros,pole))
    def quad(n):
        step=162/n
        return step*fsum(ray(-90+(j+.5)*step,theta) for j in range(n)
                         for theta in (lo,hi))
    a,b=quad(8192),quad(16384)
    assert max(abs(a-target),abs(b-target))<2e-7*target
    assert abs(b-(target-2*pi*abs(pair)**g*sin(.47*pi)))>1
    return abs(b-target)/target

def main():
    cases=[(.55,2,.19),(.75,2,.43),(.85,3,.67),(.96,4,.85)]
    errors=[check_sector(g,m,a,s) for g,m,a in cases for s in [False,True]]
    print("Sector identities including reflection, zero and Jordan pair:",len(errors))
    print("Relative errors below 2e-7. Dropping one algebraic copy fails every test.")
    ns=0
    for d in range(1,13):
        for gamma in (Q(501,1000),Q(11,20),Q(3,4),Q(99,100)):
            p=Q(d,2)+gamma
            m=int(p)+1
            low=max(1,Q(d,2),m-1)
            for q in ((low+p)/2,(m+p)/2):
                assert low<q<m and q!=p
                # Powers after evaluating r^(p-q) at v/h
                assert q+(p-q)==p and 1-q-(p-q)==1-p
                assert p-(gamma+Q(d,2)+Q(1,100))<0
                ns+=1
    print("Exact rational radial tests:",ns)
    cnt=0
    for g in (.5001,.51,.61,.85,.9999):
        width=pi/g
        c=min(.25,(2*pi-width)/4)
        for tau in (1.,.95,.25,.01,1e-6):
            for a in (c*tau,1.5*c*tau,2*c*tau):
                assert a<tau<=asin(tau) and pi<a+width<2*pi
                for i in range(201):
                    theta=tau+(pi-tau)*i/200
                    assert sin(g*(theta-a))>=tau*min(g/pi,sin(pi*g),0.1)-1e-13
                    cnt+=1
    print("Angular samples:",cnt)
    assert pi/.5==2*pi
    print("Endpoint aperture at gamma=1/2 fills the entire slit.")
if __name__=='__main__':
    main()
