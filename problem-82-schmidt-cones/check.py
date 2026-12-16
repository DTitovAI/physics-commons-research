"""Exact constants. Run with Python 3, no optimization flags."""
from fractions import Fraction as F

if not __debug__:raise ValueError("assertions required")
n=F(8)
d=1/(9*n)
assert n*(4*d+4*d**2) < F(23,50)
# lower bound uses (1-2d)^2 / (1+d^2)^2 >= 1-4d-2d^2
assert n*(4*d+2*d**2) < F(23,50)
assert (1+d*d)*F(999,1000) <= 1
assert 1-F(23,50)/n >= F(94,100)
assert 1+F(23,50)/n <= F(106,100)
assert F(1,2)*F(94,100) >= F(46,100)
assert 1+F(46,100)+F(92,100)==F(238,100)
# 4n/3 times (1/(16n)+1/(81n^2))
assert F(4,3)*(F(1,16)+1/(81*n))<F(1,9)
assert 4**2*36**2 < 81**2*n
assert 16*36 < 81*n
assert 1+F(6,36)+F(4,36) < F(3,2)*F(999,1000)
assert 1+10/(81*n)<F(3,2)*F(999,1000)
def joint_mass(n,d,eta,ceiling):
    R=4*(n*n-1)*d*d/(1+d*d)**2
    assert R<ceiling<((1-eta)/eta)**2
    assert eta**2*(1+ceiling)+2*eta*(1-eta)<1
    # q=1, two menus of n zero slopes. Compute from the common
    # and the two private blocks per pair, independently of R.
    H=(1-d*d)**2/(1+d*d)**2
    mass=eta**2*(H+n*n*(1-H))
    previous=eta**2*(1+20*n*d*d)
    assert previous<mass==eta**2*(1+R)
    print("eta",eta,"q=1 zero slopes n",n,"old",previous,"actual",mass,
          "uniform mass incl. single blocks <=",eta**2*(1+ceiling)+2*eta*(1-eta))
# d=1/(9n) makes 4*n^2*d^2=4/81 for every n. The control menu has n=8.
assert 4*n*n*d*d==F(4,81)
joint_mass(n,d,F(2,3),F(4,81))
# In the outer row test evaluate the difference and its derivative at 2.
a,b,c=F(999,1000)-F(1,648),-F(4,9),F(999,1000)-F(3,2)-F(2,648)-F(106,100)-F(46,100)
assert a>0 and 4*a+b>0 and 4*a+2*b+c>0
print("Variable menu size, exact 2/3: constants verified for all n >= 8.")
# Second construction, larger cone.
d=F(3,100)
K=F(13,4)
D=d*K
P=F(22,7)
lo=(1-D)**2/(1+d*d)
hi=(1+D)**2
assert F(1,2)+P*D+D*D/2 <= lo
assert P*D<1
assert lo+P*D+D*D/2+8*(hi-lo) <= (1+K*K)/(2*(1+d*d))
assert 9*hi <= (1+K*K)/(1+d*d)
assert 1-9*d*d*(1+d*d)>0
assert K-9*(1+d*d)*d*(1+D)>0
assert (P/2+4)**2 < 2*(F(50,3)-1)
Q=F(19,200)
assert F(32,3)*(Q*Q+d*d)<F(1,9)
assert 1+8*(4*d*d/Q+2*d*d)+d*d*(1+Q)**2/Q**2 < F(149,100) <= F(3,2)/(1+d*d)
assert 1+80*d*d <= F(3,2)/(1+d*d)
assert 4*(n*n-1)*d*d==F(567,2500)
joint_mass(n,d,F(200,303),F(567,2500))
assert 1/(F(3,2)+F(50,3)*d*d)==F(200,303)>F(33,50)
print("Eight inputs at d = 3/100: sufficient efficiency 200/303 exceeds 33/50.")
print("Column slack using 22/7 exceeds 0.002:",lo-F(1,2)-P*D-D*D/2>F(2,1000))
