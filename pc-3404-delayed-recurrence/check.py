"""Reproduce strict margins without rounding. Python 3 standard library."""
from fractions import Fraction as F
from math import factorial
assert __debug__

def exp_upper(x,n):
    # The term at n starts the tail.
    assert x>=0 and n+1>x
    return (sum(x**j/factorial(j) for j in range(n))
            +x**n/factorial(n)/(1-x/(n+1)))

# pi < 22/7 follows by integrating the identity
# x^4(1-x)^4/(1+x^2) = Q(x) - 4/(1+x^2) on [0,1].
poly=[4,0,-4,0,5,-4,1]
a=[0]*9
for i,v in enumerate(poly):
    a[i]+=v; a[i+2]+=v
a[0]-=4
assert a==[0,0,0,0,1,-4,6,-4,1]
pi_bound=sum(F(c,i+1) for i,c in enumerate(poly))
assert pi_bound==F(22,7)
E2=exp_upper(F(2),10)
Ehalf=exp_upper(F(1,2),7)
assert E2<8 and Ehalf<F(5,3)
delta=F(1,64)
gram_lower=1/(2*E2)
assert gram_lower>delta*(1+pi_bound)
assert gram_lower<F(1,16)*(1+pi_bound)
r=F(1,64)
tau=F(2)
rate=F(1,4)
K_upper=2*pi_bound
b_upper=F(1,2)*K_upper*2*F(1,8)
A=2*(1-r)**2
assert rate+b_upper*Ehalf<A
exit_upper=(1+b_upper*tau*Ehalf)*F(1,128)*8
assert exit_upper<F(1,4)
# A tube slope with strict terminal slack, using a record slope bound
# at g=2, a=1, h=1/2, C=2 and d*=1/128.
eps=F(1,2**17)
assert 2*eps<F(1,2*128**2)
v=2**25
assert 4*v*delta*eps>1+pi_bound+4
# Distinct compatible initial populations, both ends of the order interval.
assert F(2,3)*F(1,2)==F(1,3)
assert 2*F(2,3)*F(1,2)==F(2,3)
print('Gramian lower bound',gram_lower,'> (1+pi)/64')
print('Local drift margin at least', A-rate-b_upper*Ehalf)
print('Weighted exit bound at most',exit_upper,'< 1/4')
print('Sufficient final record slope',v)
# Separate checks of the quadratic variation correction and the gap
# inequalities on diagonals, including a degenerate target and Z^2 != I.
for z in ((1,-1),(2,2,1,-1),(0,-1,-3)):
    top=max(z); gap=top-max(v for v in z if v<top)
    for eff in (F(1),F(1,4)):
        for x in z:
            for y in z:
                assert (x*y-F(x*x+y*y,2)-eff*(x+y)**2/2 ==
                        (1-eff)*x*y-(1+eff)*(x*x+y*y)/2)
    for i in range(1,len(z)):
        for k in range(17):
            p=F(k,16)
            vals=[top,z[i]]
            mass=[1-p,p]
            outside=sum((w for w,x in zip(mass,vals) if x!=top),F(0))
            mean=sum(w*x for w,x in zip(mass,vals))
            assert gap*outside<=top-mean<=2*max(map(abs,z))*outside
# Observability on diagonals with no drive. With a=1, the zero-record
# generator acts as -2 I and all powers have zero target projection
# for input (0,1). For nonzero rotation the second derivative is positive.
R=(F(0),F(1))
for _ in range(4):
    assert R[0]==0
    R=tuple(-2*x for x in R)
# With H1=sigma_y/2, represent (x,b,p) by the diagonal entries
# and the real coherence. Scale the test drive to one.
def M(v):
    x,d,p=v
    return (-2*x-d,-2*d+(x-p)/2,-2*p+d)
assert M(M((F(0),F(0),F(1))))[0]==F(1,2)
print('PASS: explicit inequalities and generator coefficients')
