"""Independent polynomial integration of corners and two cutoff defects."""
from fractions import Fraction as F
def integral(poly,z):
    return sum(c*z**i*z/(i+1) for i,c in enumerate(poly))
def check(v):
    if not v:raise ArithmeticError("test")

# Half-period in coordinates y=|x|/sqrt(3). In the central part
# w=(1+2u)t-3(t²+y²)/2. In the other part w=t(1+2u-3y).
def score(u):
    def early(t):
        f=1+2*u
        P=[f*t-3*t*t/2,0,F(-3,2)]
        Q=[f*t,-3*t]
        S=[f*f,-6*f,9]
        reward=2*(integral(P,t)+integral(Q,u)-integral(Q,t))
        bulk=integral(S,u)-integral(S,t)
        atom=t*(1-u)**2
        return (reward-bulk-atom)/u,atom/u
    # exact 3/8 rule on the cubic early integrand
    vals=[early(u*i/3) for i in range(4)]
    main,corner=(u*(a+3*b+3*c+d)/8 for a,b,c,d in zip(*vals))
    # late full cap, including the atom of mass u
    tail=[u*u-1,4,-2]
    return main+integral(tail,F(1))-integral(tail,u),corner
for j in range(1,101):
    t=F(j,100)
    v,h=score(t)
    check(v==F(1,3)+t*t-5*t**3/6)
    check(h==t*(1-t)**2/2)
v,h=score(F(4,5))
check(v==F(41,75) and v+h>v)
print('100 exact front scores, optimum',v,'early corner correction',h)
# Neither restriction in (8) is automatic. Constant speed 1 has B_b=4/5.
b=F(1,5)
check(1-b>0)
# w=t f(x),  f <= b, nonconstant and nonnegative, f''>=-1,
# e.g. f=(1+cos x)/10. Then R(b)=0 and integral R=<f(f')²>=1/2000.
loss=F(1,10)**3/2
check(loss==F(1,2000))
print('failure witnesses: contact defect',1-b,'slope defect',loss)
