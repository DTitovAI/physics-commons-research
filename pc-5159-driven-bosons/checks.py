"""Rational occupation identities and a direct two-site unitary propagation."""
from fractions import Fraction as F
from math import sqrt,exp,cos,sin,pi,hypot
from cmath import exp as cexp

def hopping_checks():
    total=degenerate=0
    for scale in [4,8,17]:
        def h(n):
            return min(1,max(0,2-F(n,scale)))
        def squared(n):
            return n*h(n)**2
        for n in range(3*scale):
            assert abs(squared(n+1)-squared(n))<=6
        u0=3
        omega=32*(1+u0)*scale
        for p in [3,4,5,9]:
            shift=p**3
            def g(n):
                return (n+1+shift)**p-(n+shift)**p
            for x in range(2*scale):
                for y in range(2*scale):
                    d=u0*(x-y)
                    df=g(x)-g(y)
                    slope=F(df,d) if d else F(p*((x+1+shift)**(p-1)-(x+shift)**(p-1)),u0)
                    assert d*slope==df
                    assert abs(d)<=F(omega,4)
                    for k in [-1,0,1]:
                        c=-slope*(F(d,d+k*omega) if k else 1)
                        assert (d+k*omega)*c+df==0
                        assert x!=y or k==0 or c==0
                        total+=1
                        degenerate+=int(x==y)
    print('matrix element cancellations',total,'including zero gap',degenerate)

def gibbs_checks():
    total=0
    for i in range(24):
        for j in range(19):
            for p in range(1,i+1):
                en=lambda n:n*(n-1)//2
                assert en(i-p)+en(j+p)-en(i)-en(j)==p*(j-i+p)
                total+=1
    print('number transfer energy identities',total)

def dimer():
    # Units with U=1. The ground eigenvector is (cos a, sin a).
    U,J,b,beta=1.0,0.078,0.053,1.6
    gap=hypot(U,4*J)
    c=sqrt((1+U/gap)/2)
    s=sqrt((1-U/gap)/2)
    wm,wp=exp(-beta*(U-gap)/2),exp(-beta*(U+gap)/2)
    dw=(wm-wp)/(wm+wp+exp(-beta*U))
    comm=2*U*b*(U*U+16*J*J-4*J*b)
    coeff=dw*comm**2/(2*gap*(2*pi)**4)
    ratios=[]
    for period in [0.8,0.4,0.2,0.1,0.05]:
        def amplitude(steps):
            h=period/steps
            x,y=complex(c),complex(s)
            for k in range(steps):
                f=-2*(J+b*cos(2*pi*(k+0.5)/steps))
                v=hypot(U/2,f)
                C=cos(v*h)
                S=-1j*sin(v*h)/v
                x,y=C*x+S*(-U*x/2+f*y),C*y+S*(f*x+U*y/2)
            assert abs(abs(x)**2+abs(y)**2-1)<1e-10
            return c*y-s*x
        z=(4*amplitude(4096)-amplitude(2048))/3
        ratio=dw*gap*abs(z)**2/(2*period**6*coeff)
        ratios.append(ratio)
    assert coeff>0 and abs(ratios[-1]-1)<0.0002
    assert all(abs(a-1)>abs(b-1) for a,b in zip(ratios,ratios[1:]))
    print('two-site predicted coefficient %.9g'%coeff)
    print('T = 0.8, 0.4, 0.2, 0.1, 0.05, energy divided by predicted leading term')
    print(' '.join('%.6f'%x for x in ratios))

if __name__=='__main__':
    assert __debug__
    gibbs_checks()
    hopping_checks()
    dimer()
