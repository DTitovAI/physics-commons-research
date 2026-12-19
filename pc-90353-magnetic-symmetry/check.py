"""Exact coefficient tests and scaled numerical diagnostics for PC-90353."""
from math import comb, factorial, pi, exp, log, sqrt
from cmath import exp as cexp

def rising(a,j):
    return factorial(a+j-1)//factorial(a-1)

def algebra():
    # Laurent reduction of the Euler identity on position monomials.
    count=0
    for a in range(8):
        for b in range(8):
            for j in range(9):
                for diff in range(-5,6):
                    direct=sum((diff+2*h-j)*comb(j,h)*rising(a+1,j-h)*rising(b+1,h)
                               for h in range(j+1))
                    linear=diff*rising(a+b+2,j)
                    if j:
                        linear-=j*(a-b)*rising(a+b+3,j-1)
                    assert direct==linear
                    count+=1
    print('Coefficient tests:',count,'exact equalities')

def defect(r,L,circle,n=6000):
    # G(t) = -t^r - t^(-r), rho=1, w=0.
    # Divide by the exponential at u=1 before numerical integration.
    small=r/L
    if circle:
        A=r+1
        def sample(j):
            u=cexp(1j*pi*j/n)
            phase=L*(u-1+(u**(-r)-1)/r)+small*(u**r-1)
            return u,cexp(phase)
    else:
        # t=-lambda*u, z=-r*lambda^(r-1). Integrate in log u.
        A=1-r
        def sample(j):
            u=exp(3*j/n)
            phase=L*(u-1-(u**r-1)/r)-small*(u**(-r)-1)
            return u,exp(phase)
    mass=p=q=pq=0j
    for j in range(-n,n):
        u,v=sample(j)
        mass+=v
        p+=v*(u-1)
        q+=v*(u**(-2)-1)
        pq+=v*(u-1)*(u**(-2)-1)
    # tau*L*(V_w B_z-B B_w)/B^2, normalized by the predicted limit.
    ratio=L*(p*q/mass**2-pq/mass)/(-2/A)
    assert abs(ratio.imag)<1.e-8
    return ratio.real

if __name__=='__main__':
    assert __debug__
    algebra()
    for r in (3,5):
        for circle in (False,True):
            data=[defect(r,x,circle) for x in (300,3000,30000)]
            print('degree',r,'circle' if circle else 'ray',*(format(x,'.5f') for x in data))
            assert abs(data[-1]-1)<.001
            assert abs(data[-1]-1)<abs(data[0]-1)
            assert abs(defect(r,30000,circle,12000)-data[-1])<1.e-6
    print('The leading-order product alone gives zero instead of the tested unit limit.')
