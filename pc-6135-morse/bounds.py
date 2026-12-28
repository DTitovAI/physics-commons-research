"""Exact rational diagnostics for scalar inequalities outside the grid.
Independent of verify.py. A positive Taylor polynomial lower-bounds exp(x).
"""
from fractions import Fraction as F
from math import factorial
def check(test):
    if not test:raise ArithmeticError
def elow(x):
    check(x>=0)
    v=F(1)
    for k in range(400,0,-1):v=1+v*x/k
    return v
def decay(x):
    return 1/elow(x)
t=F('3.627')
r=F('.027')
check(decay(t)<r)
rem=16*19**3*r**18/(1-r*F(20,19)**3)
check(rem<F('1e-21'))
# Multiplicities obtained by two independent enumerations in the other files.
from collections import Counter
ns=Counter(i*i+i*j+j*j for i in range(-7,8) for j in range(-7,8))
p,q,w=[sum(ns[n]*k(n)*r**(n-1) for n in range(1,19))+rem
       for k in (lambda n:1,lambda n:n,lambda n:n*(n-1))]
# Use a closer rational upper bound when needed.
check(q<F('6.02') and w<F('.03') and t*w<F('.11') and r*t*q<F('.60'))
check(t*t*w/(6-t*w)<F('.10'))
check(36+72*F('1e-25')+sum(16*n**3*F('1e-25')**(n-3) for n in range(5,19))+rem<40)
check(decay(F(64))<F('1e-25'))
# Lost contact rows. Weaken tau to 1.697 and each successive factor to 0.16.
check(F(54,100)*F('3.141593')<F('1.697'))
x=t-F('1.697')
check(decay(x)*F(26,25)<F('.16'))
check(50*(t+1)**2*decay(25*x-t)/(1-F('.16'))<F('1e-15'))
# The normalized jet cost is at most 40 times the displayed sample estimate.
check(40*144*(t+1)**2*decay(72*x-t)/(1-F('.16'))<F('1e-30'))
check(42*65**2*decay(F(128)-3*F('1.697'))<F('1e-30'))
check(64**2*40*decay(F(128))/5<F('1e-30'))
# Tail contraction.
def series(g,n=72):
    return decay(g*n)/(1-decay(g))
def fr(g,m):
    return m*F(19)/F('.15')*series(g)
b=4000*14*series(F('.061'),1)
a=max(F('1.63')*decay(72*F('.628'))/(1-decay(36*F('.628'))),
      F('1.44')*decay(108*F('.439'))/(1-decay(72*F('.439'))))
c=a+fr(F('1.10'),400)
d=fr(F('.69'),4000)
s=fr(F('.69'),80)
check(a<F('5.1e-20') and b<920000 and c<F('6e-20') and d<F('1e-14') and s<F('7e-18'))
gain=d+c*200*b
tail=(400*c+s+F('1e-30'))/(1-gain)
check(gain<F('1e-9') and tail<F('4e-17') and 200*(b*tail+F('1e-15'))<F('1e-8'))
# Post-contact signs and final boxes.
for k,lim,low in [(400*63+4100+2,F('.031'),F('.68')),(400+121+1,F('.001'),F('.05'))]:
    check(k*F('1e-6')+5000*14**2*F('4e-17')+F('1e-12')<lim<2*F('.03')*low)
check(5*64**3*F(95,32)*decay(126-F('1.069')*F(95,32))<F('1e-40'))
check(5*(t+1)**3*23*decay(22*t-23*F('1.069'))<F('1e-12'))
check(elow(F(32))/64-12*64>10**8)
check(F(22**2,2)*decay(F(22,32))>100)
check(1-F('1.069')/23-(1+F(24,32))/23>F('.87'))
check(elow(F('1.068'))*F('.87')*(11-F(22**2,192))>15)
check(9*3*23*decay(F(20))/(1-3*decay(F(10)))<F('.1'))
print("PASS exact scalar bounds")
# Negative control for the Gaussian pressure derivative.
# Omitting -1/t adds exp(-tn)/t. Its pressure sum changes by -sum n exp(-tn).
check(-6*decay(F(4))<0)
print("Omitting -1/t fails the exact zero-pressure identity.")

