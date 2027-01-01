"""Rational test of the moving product chart for a periodic shear."""
from fractions import Fraction as Q

# At time s use H_s(u,v)=A'(s)*u^2/2 with a periodic primitive
# A(s)=(k*s mod 1)^3 * (1-(k*s mod 1))^3.
# X_H=(0,A'(s)*u) with sigma=du wedge dv.
def phase(t,k):
    x=(k*t)%1
    return (x*(1-x))**3,3*k*x**2*(1-x)**2*(1-2*x)

n=0
for k in range(1,21):
    for j in range(17):
        t=Q(j,17)
        for q in (Q(-1,10),Q(0),Q(1,2),Q(7,11)):
            A0,B0=phase(t,k)
            A1,B1=phase(t+q,k)
            assert (A1,B1)==phase(t+Q(1,k)+q,k)
            for dq in (Q(-3,7),Q(0),Q(2,7)):
                u=Q(2,9)
                # Differentiate v=w_v+(A(t+q)-A(t))*u along split flow.
                dv=B0*u+((1+dq)*B1-B0)*u
                assert dv==(1+dq)*B1*u
                # transverse mixed terms in du wedge dv - dH wedge dtheta
                def push(tangent):
                    dr,dx,dy,dz=tangent
                    return dr,dx,dy,dz+(A1-A0)*dy+B1*u*dx
                def form(a,b):
                    return a[0]*b[1]-b[0]*a[1]+a[2]*b[3]-b[2]*a[3]
                a=(t,q+dq,u,Q(4,9))
                b=(u,1,Q(-2,11),t)
                x,y=push(a),push(b)
                assert form(x,y)-B1*u*(x[2]*y[1]-x[1]*y[2])==form(a,b)
                if q==0 and dq!=0 and B1:
                    assert dv!=B0*u
                n+=1
print("Shear transport, phase periodicity and mixed-form checks:",n)
