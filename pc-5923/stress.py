"""Two diagnostic calculations, both separate from the particle test."""
from math import pi, exp, sqrt, acos, fsum, sin, cos, log

def screening(n,mode=8,wrong=False,depth=16):
    k=2*pi*mode/640
    kappa=.05/640
    sigma=.6
    d=.0008
    root=[sqrt(i) for i in range(depth+1)]
    # A causal integral equation, with integration panels aligned on the pulse.
    t=[i*d/n for i in range(n)]+[d+(1-d)*i/n for i in range(n+1)]
    w=[(t[min(i+1,2*n)]-t[max(i-1,0)])/2 for i in range(2*n+1)]
    def source(x):
        s=min(1.,max(0.,x/d))
        return 6*s*(1-s)/d
    def kernel(x):return x*exp(-x-.5*(sigma*k*x)**2)
    history=[]
    for i,x in enumerate(t):
        field=-kappa*fsum(kernel(x-t[j])*history[j]*w[j] for j in range(i))
        history.append(field+source(x))
    # Independent velocity Hermite evolution with Poisson solve.
    def solve(m):return kappa*m[0]/(1j*k)*(mode if wrong else 1)
    def rhs(x,m):
        dv=[-m[j]-1j*k*sigma*(root[j]*m[j-1]+root[j+1]*m[j+1]) for j in range(depth)]
        dv[1]+=(solve(m)+source(x))/sigma
        return dv+[0j]
    def step(m,c,dv):return [u+c*v for u,v in zip(m,dv)]
    m=[0j]*(depth+1)
    for x,y in zip(t,t[1:]):
        dt=y-x
        a=rhs(x,m)
        b=rhs(x+dt/2,step(m,dt/2,a))
        c=rhs(x+dt/2,step(m,dt/2,b))
        z=rhs(y,step(m,dt,c))
        m=[mi+dt*(ai+2*bi+2*ci+zi)/6 for mi,ai,bi,ci,zi in zip(m,a,b,c,z)]
    return history[-1],solve(m).real
for n in (64,128,256,512):
    a,b=screening(n)
    print('harmonic 8 panels, Volterra, Hermite, gap',n,a,b,abs(a-b))
assert abs(a-b)<2e-10 and -.000029<b<-.000028
a,c=screening(256,8,True)
print('wrong mode factor',c)
assert abs(c-a)>.00018

# A manufactured density n=1+rho*cos(k x) links the PIC grid to Gauss.
def harmonic(n,m,L=640,lam=.05,rho=.5):
    k=2*pi*m/L
    exact=(lam/L)*rho/k
    e=[]; tot=0
    for j in range(n):
        cell=(1+rho*cos(2*pi*m*j/n))/n
        step=lam*(cell-1/n)
        e.append(tot+.5*step)
        tot+=step
    mean=fsum(e)/n
    sine=2*fsum((v-mean)*sin(2*pi*m*j/n) for j,v in enumerate(e))/n
    energy=fsum((v-mean)**2 for v in e)*L/(2*lam*n)
    ratio=sine/exact
    eratio=energy/(exact**2*L/(4*lam))
    print("Gauss harmonic, grid, E ratio, energy ratio",m,n,ratio,eratio)
    assert abs(ratio-1)<2e-5 and abs(eratio-1)<4e-5
    assert abs(ratio*ratio-eratio)<1e-11
    assert abs(ratio/L-1)>.9 and abs(eratio/L-1)>.9
for mode in [1,3,8]:harmonic(4096,mode)

# Fraction of favourable phases in the straight flight high-speed pulse test.
def envelope(y):
    if y<.05:return 1-y*y/40+y**4/4480-y**6/967680
    return abs(24*(sin(y/2)-y*cos(y/2)/2)/y**3)
# Direct quadrature is sensitive to a factor two lost in the trigonometric expression.
for y in (.05,.1,2.,3.,6.,10.):
    n=16384
    integral=fsum(6*(i/n)*(1-i/n)*cos(y*(i/n-.5)) for i in range(n))/n
    assert abs(abs(integral)-envelope(y))<3e-8
def hit(beta,R,n):
    h=.00075*beta/(beta-1)
    threshold=.8
    z=R*h*2*pi*8/640
    x=min(1.,3/(threshold*z))
    def item(t):
        u=envelope(z*t)
        return (beta*t**(beta-1)*acos(threshold/u)/pi if u>threshold else 0.)
    return x/n*fsum(item((i+.5)*x/n) for i in range(n))
for beta in (4,8):
    for N in (8192,32768):
        q=[hit(beta,R,N) for R in (100,100000,200000,400000)]
        print('one pulse: beta, panels, probabilities, high-speed log2 ratio',beta,N,q,log(q[-2]/q[-1],2))
        assert abs(log(q[-2]/q[-1],2)-beta)<1e-8
        assert q[0]>.19 and q[-1]<1e-4
        assert abs(q[1]-{4:.00221037927,8:.00011437805}[beta])<2e-8
print('OK')
