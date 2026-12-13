"""Ball enclosures for the changing Dirichlet heat gradient and its moments."""
from flint import arb as A, arb_mat as Mat, ctx
from functools import lru_cache

TIMES=[100,125,160,200,250,300,400,500,650,800,1000,1250,1500,1800,
       2200,2700,3300,4000,5000,6000,7200,8500,10000]  # hundredths
DEG=[80,72,64,56,50,46,40,36,32,30,26,24,22,20,18,16,16,14,14,12,12,10,10]
RATE=[1750,1600,1430,1280,1130,1010,830,690,530,410,290,170,80,20,
      0,0,0,0,0,0,10,50,100]  # ten-thousandths
H=26
SIZES=[H+3+d//2 for d in DEG]
RMAX=max(SIZES)
ROWS=2*RMAX+8
J=32

def heat(i):
    t=A(TIMES[i])/100
    d=DEG[i]
    tau=t+A(5)/64
    q=[(A(j)+A(1)/2)*A.pi() for j in range(64)]
    delta=A(1)/40
    h=delta**4/(4*(1-delta**2/2))
    c=[(1+h*x*x)*(-x*x*tau/500).exp()/10 for x in q]
    assert sum(c)<A(61)/100
    curvature=sum(v*(x*x/500)**2 for x,v in zip(q,c))
    alpha=(4*tau*d/500).asinh()/2
    maxval=sum(v*(x*alpha.sinh()).cosh() for v,x in zip(c,q))
    err=4*maxval*(-alpha*d).exp()/(alpha.exp()-1)
    assert err<A(21)/10**6
    nodes=[(A(2*r+1)/(2*d+2)) for r in range(d+1)]
    f=[sum(v*(x*u.cos_pi()).cos() for v,x in zip(c,q)) for u in nodes]
    coeff=[(2 if l else 1)*sum(v*(l*u).cos_pi() for u,v in zip(nodes,f))/(d+1)
           for l in range(0,d+1,2)]
    return curvature,coeff

def average(n):
    return A(0) if n%2 else A(1)/(1-n*n)

@lru_cache(None)
def conversion(n):
    # Column i is Legendre polynomial i in the first-kind Chebyshev basis.
    with ctx.workprec(400):
        return convert_high(n)

def convert_high(n):
    p=Mat(n,n)
    p[0,0]=p[1,1]=1
    for j in range(1,n-1):
        for i in range((j+1)%2,j+2,2):
            z=((p[i-1,j] if i else A(0))+p[i+1,j])/2 if i+1<n else p[i-1,j]/2
            if i==1: z+=p[0,j]/2
            p[i,j+1]=((2*j+1)*z-j*p[i,j-1])/(j+1)
    return p

def legendre_weight(c,n):
    # Gram of multiplication by sum c_l T_{2l} in Legendre coordinates.
    moment=[sum(v*(average(m+2*l)+average(m-2*l))/2 for l,v in enumerate(c))
            if m%2==0 else A(0) for m in range(2*n)]
    gram=Mat(n,n)
    for i in range(n):
        for j in range(i%2,n,2):
            gram[i,j]=(moment[abs(i-j)]+moment[i+j])/2
    p=conversion(n)
    return p.transpose()*gram*p

def schedule():
    assert len(TIMES)==len(RATE)==len(DEG)
    assert all(r>=0 for r in RATE)
    assert TIMES[0]==100 and TIMES[-1]==10000
    costs=[]
    data=[]
    for i,t in enumerate(TIMES):
        curv,coeff=heat(i)
        data.append((SIZES[i],A(RATE[i])/10000,legendre_weight(coeff,2*SIZES[i]+4)))
        if i+1<len(TIMES):
            dt=A(TIMES[i+1]-t)/100
            assert dt>0
            costs.append((dt*(RATE[i]+RATE[i+1])/20000,
                          curv*dt**3/12+dt*22/10**6))
    g=sum(v[0] for v in costs)
    e=sum(v[1] for v in costs)
    print('integrated nominal rate, profile error, combined',g,e,g+6*e,flush=True)
    assert g+6*e < A(13)/10
    # Positive cosine coefficients. Compare the first unit of time with t=1.
    delta=A(1)/40
    h=delta**4/(4*(1-delta**2/2))
    gap=A(0)
    at0=A(0)
    for j in range(256):
        q=(A(j)+A(1)/2)*A.pi()
        r=q*q/500
        v=(1+h*q*q)*(-q*q/6400).exp()/10
        gap+=v*((1-(-r).exp())/r-(-r).exp())
        at0+=v
    assert gap+A(22)/10**6 < A(351)/1000
    assert at0 < A(23)/10
    # Integral upper bounds by right endpoints of a nondecreasing exponent.
    rate=A(RATE[0])/10000+A(12)/5*A(351)/1000
    budget=rate.exp()
    for i,(x,y) in enumerate(costs):
        rate+=x+A(12)/5*y
        budget+=rate.exp()*(TIMES[i+1]-TIMES[i])/100
    print('early discrepancy integral before padding',gap)
    print('exponential factor and integral bound',rate.exp(),budget,flush=True)
    assert rate.exp()<A(77)/10 and budget<643
    return data

def gradient_bound(V):
    # V is an aggregate Legendre coefficient matrix for a sum of squares.
    n=V.nrows()
    P=conversion(n)
    Q=P*V*P.transpose()
    a=[A(0)]*(2*n-1)
    for i in range(n):
        for j in range(n):
            a[abs(i-j)]+=Q[i,j]/2
            a[i+j]+=Q[i,j]/2
    return sum(abs(z) for z in a).sqrt()
