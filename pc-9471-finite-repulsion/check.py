"""Deterministic checks of the coefficient, standard library only."""
from math import pi, exp, sqrt
from fractions import Fraction as F
from itertools import product

def algebra():
    count=0
    for d,D,g,p in product((2,3,5),(1,2),(F(1,3),F(1),F(7,2)),range(1,12)):
        # p denotes the squared pair wave number.
        mu=2*D*p
        k=F(p*p,1)/(g+mu)**2
        old=F(4,2*D**2*d**2)*k*mu/(2*g*(2*g+mu))
        single=4*D*k*(1/(2*g)-1/(2*g+mu))
        assert old==single/(2*D**3*d**2)>0
        # Eigenmodes symmetric or skew in the two component indices.
        for sign in (1,-1):
            r=F(1,2*g)-sign/(2*g+mu)
            assert r==((1-sign)*2*g+mu)/(2*g*(2*g+mu))>0
        count+=1
    assert F(1,2)-F(-1,2)==1 and F(1,2)-F(1,2)==0
    print('exact mode and pair normalizations',count)
    # Weighted cancellation on one fixed pair. a,b are the gradients
    # of the remaining external potential in the two slots.
    ct=0
    for a,b,f,h in product(range(-2,3),repeat=4):
        internal=2*f*h
        extra=-(a-b)*h
        divergence=-internal
        derivative=(a-b)*h
        assert divergence+derivative+internal+extra==0
        if a!=b and h: assert divergence+internal+extra!=0
        ct+=1
    print('external Gibbs derivative controls',ct)

def solve(mass,h,w,edge,m,rhs):
    n=len(w)
    c=[]; t=[]
    for i in range(n):
        r=(i+.5)*h
        left=2*(i*h)*edge[i]/h**2
        right=2*((i+1)*h)*edge[i+1]/h**2
        if i==n-1:right*=2
        diag=(mass+2*m*m/r**2)*r*w[i]+left+right
        z=rhs[i]*r*w[i]
        if i:
            diag-=left*c[-1]
            z+=left*t[-1]
        assert diag>0
        c.append(right/diag)
        t.append(z/diag)
    for i in range(n-2,-1,-1): t[i]+=c[i]*t[i+1]
    return t

def radial(g,n,R,amp):
    # d=2, D=1. amp=None is the linearized Gaussian force.
    h=R/n
    def shape(x):
        if amp is None:return 1.,x*exp(-x*x/2)
        if x>=1:return 1.,0.
        den=1-x*x
        phi=amp*exp(-x*x/den)
        return exp(-phi),phi*2*x/den**2
    r=[(i+.5)*h for i in range(n)]
    w,f=zip(*(shape(x) for x in r))
    edge=[shape(i*h)[0] for i in range(n+1)]
    u=solve(g,h,w,edge,1,f)
    du=[((u[i+1] if i+1<n else -u[i])-(u[i-1] if i else -u[i]))/(2*h) for i in range(n)]
    total=0.
    for m,sign in [(0,1),(2,-1)]:
        a=[(s+sign*v/x)/2 for s,v,x in zip(du,u,r)]
        v=solve(2*g,h,w,edge,m,a)
        total+=sum(x*y*z*(z/(2*g)-b) for x,y,z,b in zip(r,w,a,v))
    return 2*pi*h*total

def fourier(g):
    # The two-dimensional Fourier transform is 2 pi exp(-p^2/2).
    h=.0005
    return pi*h*sum(p**5*exp(-p*p)/(g+2*p*p)**2*(.5/g-1/(2*g+2*p*p))
                    for p in (h*(i+.5) for i in range(18000)))

def test():
    algebra()
    for g in (1.,3.):
        v=radial(g,8000,24.,None)
        w=fourier(g)
        print('Gaussian control gamma %.0f radial %.7f Fourier %.7f'%(g,v,w))
        assert abs(v/w-1)<.0001
    for g in (.5,1.,2.):
        vals=[radial(g,n,R,2.) for n,R in [(4000,16.),(8000,16.),(12000,24.)]]
        print('fixed bump gamma %.1f estimates'%g,*('%.7f'%x for x in vals))
        assert min(vals)>0 and abs(vals[0]/vals[1]-1)<.001 and abs(vals[2]/vals[1]-1)<.0001
    print('finite checks passed')
if __name__=='__main__':
    assert __debug__
    test()
