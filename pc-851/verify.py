"""Exact rational certificate for the P1-19 analytic lower bound. Python 3."""
from fractions import Fraction as R

if not __debug__:
    raise RuntimeError("This certificate requires assertions. Do not use -O.")
def up(x, places=7):
    return R(-(-x * 10**places // 1), 10**places)
def rootup(x, n, k=7):
    lo, hi = 0, 1
    while R(hi,10**k)**n < x:
        hi *= 2
    while hi-lo > 1:
        c=(lo+hi)//2
        if R(c,10**k)**n < x: lo=c
        else: hi=c
    y=R(hi,10**k)
    assert y**n >= x
    return y

b=R('0.135')
A=R('0.01886')
s=R(5,3)
assert s/A==R(250000,2829)
assert (80*A)**5 > R(125,16)
# Extreme point of the sorted majorization relaxation (decreasing caps).
def mass(caps):
    a=R('7.88')-19*b
    assert len(caps)==19 and caps==sorted(caps,reverse=True)
    rs=[]
    for z in caps:
        t=min(a,z-b)
        rs.append(b+t)
        a-=t
    assert a==0 and rs==sorted(rs,reverse=True)
    return 1+sum(r**3 for r in rs)
assert mass([1]*19)==R('7.0471005')
assert mass([1]*4+[R('.74')]*15)<R('6.3')
assert mass([1]*5+[R('.89')]*14)<R('6.8')
# Convex secant at each endpoint, all four corners.
W=R('2.457')
V=R('.42')
Wwall=R('1.229')
for a in (b,R(1)):
    for c in (b,R(1)):
        assert (W-V*(int(a==1)+int(c==1)))**3 >= 1/a+1/c
assert Wwall**3 >= 1/(4*b)

def lag(n,r,t,D):
    # Coefficients at t, for the n chosen contacts. The last one may be the wall.
    d=R(0)
    h=R(1)
    assert R('.92')**5 > R(4,5)**2 and R('1.32')**5>4
    for j in range(n):
        d=1+R(5,4)*d
        factor=R(1) if j==0 else rootup(r**-13,10)
        h=up(R('.92')*factor*t*rootup(h**5,4)/d)
    h=up(h*R('1.32'))
    # F_wall <= 2 W_wall^(3/2), using kappa_wall <= 2.
    assert 2**5 >= 2**2 * R(5,4)**3
    eps=up(2*rootup(h**3,2)*t/(1+R(3,2)*d))
    assert eps<R('.001') and A*t>=D
    assert eps <= {6:R('.0001972'),7:R('.0001232')}[n]
    print("early flux:",n,"contacts, E_wall^(2/5) cap",h,"impulse cap",eps)
lag(6,R('.74'),R('1.6'),R('.030'))
lag(7,R('.89'),R('2.3'),R('.043'))

# The entries are (100 lambda, 100 y, 100 H). Last tuple repeats through i=19.
rows=[
('1','5.9','0',1,283,[(94,94,113),(80,120,251),(63,126,394),(46,118,531),(25,90,639),(13,62,664),(13,62,664)]),
('5.9','6.3','0',38,286,[(94,96,113),(81,122,251),(66,130,396),(50,126,537),(32,106,657),(14,64,714),(14,64,714)]),
('6.3','6.8','.030',44,303,[(94,96,113),(82,122,251),(68,134,397),(54,132,541),(38,118,670),(20,86,761),(14,68,770)]),
('6.8','7.05','.043',51,311,[(94,96,113),(83,124,251),(69,134,398),(55,136,543),(40,124,676),(24,98,776),(14,70,799)])]

def mul(f,g):
    h=[R(0)]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,c in enumerate(g):
            h[i+j]+=a*c
    return h
def avg(f):
    return sum(v*s**i/(i+1) for i,v in enumerate(f))
phi=[R(1,4),R(1),-R(1,2)]
V3=avg(mul(phi,mul(phi,phi)))
for lo,hi,D,pen,cap,pars in rows:
    lo,hi,D=map(R,[lo,hi,D])
    d=D-R('.001') if D else R(0)
    H=[]
    for i,(a,c,f) in enumerate(pars+[pars[-1]]*12,1):
        lam,y,h=[R(t,100) for t in [a,c,f]]
        assert 0<=lam<=1 and y>0 and h>0
        u=(1-lam)*(s-d)+lam+(hi*(1-lam)**2+y*y)/(2*y)
        v=(2*lam-1)/(2*y)
        xmax=min(R(i),hi)
        assert u>0 and u+v*xmax>0
        x=xmax if v>=0 else min(xmax,-3*u/(5*v))
        assert x**3*(u+v*x)**2<=s*s*h**3, (lo,i)
        H.append(h)
    coeff=[H[j]+H[j+1] for j in range(18)]+[H[-1]]
    need=max(R(0),(lo-1-19*b**3)/(1-b**3))
    penalty=H[0]
    for w in sorted(coeff):
        take=min(R(1),need)
        penalty+=take*w
        need-=take
    assert need==0 and penalty>=pen
    B=Wwall*hi+W*sum(H)-V*pen
    assert B<cap
    J=avg(mul(phi,[-D*D/2,1+d,-R(1,2)]))
    assert J>0 and J**3>A**5*V3*cap**3
    print('M in',lo,hi,'uniform B <',cap,'cubic ratio >=',int(100000*J**3/(A**5*V3*cap**3)),'/ 100000')
print("PASS: max F_wall > 0.01886 by t = 250000/2829, hence inf J >= 0.01886/F_ref > 1/80.")
