"""Exact arithmetic for constants and scalar estimates. Python 3, no packages."""
from fractions import Fraction as F
from math import comb

def check(p):
    if not p:
        raise ArithmeticError("certificate failed")

def add(*seq):
    return [sum((a[k] for a in seq if k<len(a)), F(0)) for k in range(max(map(len,seq)))]
def mul(*seq):
    v=[F(1)]
    for a in seq:
        w=[F(0)]*(len(v)+len(a)-1)
        for i,x in enumerate(v):
            for j,y in enumerate(a):
                w[i+j]+=x*y
        v=w
    return v
def power(a,n):
    return mul(*([a]*n))
def times(c,a):
    return [c*x for x in a]
def sub(a,b):
    return add(a,times(-1,b))
def shift(a):
    return [sum(a[i]*comb(i,j) for i in range(j,len(a))) for j in range(len(a))]

# Coefficients in z = (rho/bar_rho)^(1/3)
num=times(2,power([1,1,1],2))
den=times(3,[1,2,3])
check(mul(den,[1,-2,1])==times(9,[F(1,3),0,0,F(-4,3),1]))
check(mul(num,[1,-2,1])==[2,0,0,-4,0,0,2])
d=sub(num,den)
check(all(x>=0 for x in shift(d)))
check(mul([-1,1],[1,3,6,2])==d)
C=F(3,10)
poly=shift(sub(times(C**3,mul(power(den,3),power([-1,0,0,1],2))),power(d,3)))
check(poly[0]==poly[1]==0 and min(poly[2:])>0)
print('Reciprocal weight and upward correction certified')

# T=9*pi/S=3*2^(4/3)*pi^(-1/3) ; T^3 = 432/pi.
# Machin formula and alternating series
def at(x,n):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
pilo=16*at(F(1,5),8)-4*at(F(1,239),3)
check(pilo>F(314159,100000))
T=F(5162,1000)
check(T**3*pilo>432)
def rootup(x,n):
    a=F(n,10**6)
    check(a**3>x)
    return a
dip=rootup(F(1,3**4),231121)
quad=rootup(F(4,5**4),185664)
check(quad<dip)
for label,b0,eta,bound in [('balanced',dip,F(1,125),F(1255,1000)),
                            ('dipole-free',quad,F(1,12),F(1255,1000))]:
    u=F(4,100) if label=='balanced' else F(190786,10**6)
    check(u**3>=eta**2)
    check(T*(b0+C*u)<bound)
    print(label,'upper bound',float(T*(b0+C*u)))

# Unrestricted amplitudes when moments through order three vanish
A=F(89,100)
B=F(27,100)
p=times(100,sub(mul(den,[A,0,B]),num))
check(p==[67,134,282,-238,43])
check(all(sum(p[i]*comb(i,j)*3**(i-j) for i in range(j,5))>0 for j in range(5)))
check(all(sum(p[i]*comb(4-i,j)*3**i for i in range(5-j))>0 for j in range(5)))
t0=F(47,100)
u=F(39,50)
mass=2*(F(1,4)-2*t0/3+t0**2/2)
H0=(4*u*(F(59,62)-t0)-u**4)/59
q=F(57,100)
check(H0>0 and mass**2 < (q*19*H0)**3)
lamb=F(243,1000)
check(T*lamb<F(1255,1000))
d4,d5=F(107,100),F(925,1000)
for j,lim in [(4,d4),(5,d5)]:
    k=lim*lamb-B*q
    gamma=(F(j)+F(1,2))**2-F(9,2)*B*q/k
    check(k>0 and gamma>0 and 4*gamma**2*k**3>(lim*A)**3)
    print('degree',j,'effective squared frequency >',int(gamma))
check(4*35*6>25**2)
r4=rootup(F(4,9**4),84794)
z4=rootup(F(21,4)**2,3020692)
y=F(42,100)
check(lamb>A*r4 and B*z4*r4<y*(lamb-A*r4))
check(d5+(1-d5/d4)*y<1)
print('Four and above: coefficient below',float(T*lamb),'dual norm squared at most',float(d5+(1-d5/d4)*y))

def integral(i,j):
    # integral_0^1 x^i (1-x)^j dx
    return F(1,(i+j+1)*comb(i+j,i))
norm=28*29*30
check(norm*integral(2,27)==2)
direct=2*norm*(integral(1,27)-sum(a*integral(i+1,55)
                                  for i,a in enumerate([1,28,406])))
i3=norm**4*integral(2,36)**3/(4*pilo)
def radial_demo(n,bits=24):
    Q=2**bits
    Q30=Q**30
    r=[]
    for j in range(2*n):
        lo,hi=0,Q
        while hi-lo>1:
            x=(lo+hi)//2
            if 2*n*(Q-x)**28*(Q**2+28*x*Q+406*x*x)>=(2*n-j)*Q30:
                lo=x
            else:
                hi=x
        r.append(lo)
    grid=2**36
    total=0
    for j in range(n):
        d=r[j]+r[2*n-j-1]
        check(d>0)
        total+=(Q*grid+d-1)//d
    E=F(total,n*grid)
    check(direct>E)
    print('Trial grid',n,'D',float(direct),'upper E (decimal display)',float(E),
          'lower ratio (decimal display)',float((direct-E)**3/i3)**(1/3))
    check((direct-E)**3>F(1255,1000)**3*i3)
radial_demo(8192)

# No exact symmetry. Criterion at a geometric median.
a3,b3=F(33,10),F(23,100)
p3=times(100,sub(mul(den,[a3,0,b3]),num))
check(all(sum(p3[i]*comb(i,j)*19**(i-j) for i in range(j,5))>0 for j in range(5)))
check(all(sum(p3[i]*comb(4-i,j)*19**i for i in range(5-j))>0 for j in range(5)))
tau=F(1,8100)
r=F(296,100000)
check(r**3>27*tau**2/16)
med=T*(a3*r+b3*(1+F(2,303))*(1+25*tau))
check(med<F(1255,1000))
check(2*T/9<F(1148,1000))
print('Median criterion, upper coefficient',float(med))

# Elementary moment and obstruction checks in Sections 6 and 7
def average(poly):
    return sum(F(x,j+1) for j,x in enumerate(poly))
for cutoff,expected in [([0,1],1),(times(F(1,4),power([-1,3],2)),F(1,2)),(mul([0,1],power([-1,2],2)),F(1,3))]:
    check(sum(cutoff)==1 and 2*average(cutoff)==expected)
def evaluate(poly,t):
    return sum(a*t**j for j,a in enumerate(poly))
z=F(9,4)
r3cube=F(4,7**4)
check(r3cube*z**6<F(1,4))
check(r3cube*(evaluate(num,z)/evaluate(den,z))**3>F(26,100)**3)
print('Moment constants and scalar obstruction certified')

# Finite concentration test, with no assumption on individual moments.
u0=F(19,20)
cap2=(1-u0**9)/3
cap43=(1-u0**7)*F(3,7)
C1u=F(1148,1000)
pow2=F(1588,1000)
check(pow2**3>=4)
theta=F(1,140)
capcoeff=(C1u*cap43/cap2+(1/(2*cap2)-1)*C1u*pow2*theta)/(1-theta)
check(capcoeff<F(1255,1000))
print('Cap comparison at radial cost fraction 1/140',float(capcoeff))
