"""Small identity tests and a numerical consistency check. See proof.md."""
from fractions import Fraction as Q
from math import exp, pi, sqrt

def edge():
    # All Y derivatives below are divided by Y(1).
    U,U1,U2,R=map(Q,(1,-4,20,2))
    D=R-U*U
    R1=U*(1+2*U1)*R/D
    D1=R1-2*U*U1
    R2=((U1*(1+2*U1)+2*U*U2)*R+U*(1+2*U1)*R1-D1*R1)/D
    B1=4*U*U1-R1
    B2=4*(U1*U1+U*U2)-R2
    c2=(B2+R1)/2
    Y1=1/D
    Y2=(U-D1)*Y1/D
    assert (R1,D1,R2,B1,B2,c2,Y1,Y2)==(-14,-6,150,-2,-6,-10,1,7)
    xi=-1/R
    uncorrected=c2*xi**2+(Y1-Y2)*xi
    assert uncorrected==Q(1,2)
    correction=(Y1-Y2)/2-c2/4
    assert uncorrected+correction==0
    print('Exact: R derivatives -14, 150. Quadratic boundary remainder 1/2 -> 0')
    Sw=-1/(2*U*U)
    Bw=-4*U*Sw
    assert B1*Sw==1 and Bw==2
    for z in (Q(-3),Q(0),Q(1,7)):
        for f in (Q(-2,5),Q(1),Q(3)):
            assert U*z*z-D*(f+Bw*z)*z+f*z==-z*z
    for x in (Q(1),Q(3,2),Q(2),Q(10)):
        u=x**(-4)
        u1=-4*x**(-5)
        for r in (Q(3,2),Q(2),Q(3)):
            assert 1+u1-(u1-u*u/(r-u*u))==r/(r-u*u)
    print('Exact sample checks: leading boundary dissipation and bulk damping passed')

def integrate(steps):
    # y = 1 - 1/x. Integrate A and H to the compactified endpoint.
    def rhs(y,A):
        q=1-y
        D=sqrt(q**16+2*A)
        return q*q*(q**8+D), q*q/D
    h=1/steps
    A=H=0.0
    for j in range(steps):
        y=j*h
        a,b=rhs(y,A)
        c,d=rhs(y+h/2,A+h*a/2)
        e,f=rhs(y+h/2,A+h*c/2)
        g,k=rhs(y+h,A+h*e)
        A+=h*(a+2*c+2*e+g)/6
        H+=h*(b+2*d+2*f+k)/6
    R=sqrt(2*A)
    return R,H,exp(-H)*sqrt(R)/(2*sqrt(pi))

if __name__=='__main__':
    assert __debug__
    edge()
    first=integrate(2048)
    last=integrate(4096)
    assert max(abs(x-y) for x,y in zip(first,last))<1e-9
    assert .82007411 < last[0] < .82007414 and .16164746 < last[2] < .16164748
    print('Numerical only: R_infty %.8f, H_infty %.8f, c_* %.8f'%last)
