"""Supplementary tests. Standard library, no Hilbert-space cutoff for coherent overlaps."""
from fractions import Fraction as F
from math import exp, cosh, log, tanh, sqrt, comb
from itertools import product

assert __debug__
def close(a,b):
    assert abs(a-b) < 2e-10, (a,b)

# Part (c). Even and odd numbers of vacuum atoms give the Jordan masses.
for m in range(1,81):
    mass = [sum(comb(m,j)*2**(m-j) for j in range(i,m+1,2)) for i in range(2)]
    assert mass[0]-mass[1] == 1 and sum(mass) == 3**m
    p = F(2,3**m+1)
    assert (1-p)/mass[1] - p == 0
    q = p*F(1001,1000)
    assert (1-q)/mass[1] - q < 0
for j in range(20):
    assert sum((-1)**k*comb(j,k) for k in range(j+1)) == int(j==0)
close(sum((-0.5)**j for j in range(1,150)), -1/3)
for j in range(5001):
    lam = j/1000
    assert exp(-lam)*(1+2*lam) <= 2*exp(-0.5)+1e-15
print("signed tensor masses through 80, parity, Poisson maximum and excess acceptance control passed")
print("classicality-preserving rate lower %.10f" % ((1-log(2))/(2*log(3))))

# Part (a). Enumerate both tap addresses and keep one photon only on different addresses.
for M in (1, 2, 3, 8, 30, 100):
    r = F(sum(i!=j for i in range(M) for j in range(M)), 2*M*M)
    y = F(0)
    for _ in range(25):
        y = (F(1,2)+r*y)/2
    close(y, F(M,3*M+1))
    print("taps",M,"25-round yield %.10f" % float(y))

# Part (b). Propagate the four input coherent terms with their signs.
def ov(z,w):
    return exp(-0.5*(z-w)**2)
def cat(z,w,par):
    return (ov(z,w)+par*ov(-z,w))/sqrt(2*(1+par*ov(z,-z)))
def directly(a,par):
    terms = []
    for l,r in product((1,-1), repeat=2):
        coef = (1 if l==1 else par)*(1 if r==1 else par)/(2*(1+par*ov(a,-a)))
        # port one and both halves of port two
        terms.append((coef, a*(l+r)/sqrt(2), a*(l-r)/2))
    b = a*sqrt(2)
    def detect(z,k):
        if k in (1,-1):
            return cat(a,z,k)
        c = cat(a,0,1)
        return (ov(0,z)-c*cat(a,z,1))/sqrt(1-c*c)
    total = 0
    out = [0.0]*3
    fidelity_numerators = [0.0]*3
    for (ci,x,y),(cj,w,z) in product(terms,repeat=2):
        total += ci*cj*ov(x,w)*ov(y,z)**2
        for h,k in enumerate((0,1,-1)):
            c = ci*cj*detect(y,k)*detect(z,k)
            u = ov(x,w)
            if k==1:
                u -= cat(b,x,1)*cat(b,w,1)
            out[h] += c*u*ov(y,z)
            if k==0:
                fidelity_numerators[h] += c*cat(b,x,1)*cat(b,w,1)*ov(y,z)
            else:
                fidelity_numerators[h] += c*u*cat(a,y,k)*cat(a,z,k)
    close(total,1)
    for p,f in zip(out,fidelity_numerators):
        close(p,f)
        assert p >= -1e-12
    assert sum(out) <= 1+1e-12
    return out

for a in (0.2, 0.5, 1, 1.5, 2, 3, 5):
    x = a*a
    t,s = tanh(x),exp(-2*x)
    rows = []
    for e in (1,-1):
        p,r,q = directly(a,e)
        denom = 4*(1+e*s)**2
        close(p, 2*(1+s*s)*(1-1/cosh(x))/denom)
        close(r, (1+s)**2*(1-1/cosh(2*x))/denom)
        close(q, (1-s)**2/denom)
        rows.append((p,r,q))
    yp,ym = 0,0
    for _ in range(40):
        yp,ym = [(p+r*yp+q*ym)/2 for p,r,q in rows]
    close(yp, (1+t*t)*(1-1/cosh(x))/(6+1/cosh(2*x)))
    close(ym*t*t,yp)
    upper = tanh(x)/(2*tanh(2*x))
    close(upper,(1+t*t)/4)
    assert max(yp,t*t/4) < upper
    print("alpha %.1f  prior lower %.9f  recycled %.9f  upper %.9f" % (a,t*t/4,yp,upper))
print("Both parities checked by coherent Gram matrices, including conditional fidelities.")
print("These tests do not certify asymptotic optimality.")
