"""Local controls for the three iterations on YM-E5. No network or dependencies."""
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext
from math import comb, prod, pi, sqrt, exp, log, cosh, sin, fsum
from bisect import bisect
import json

def verify(p,what):
    if not p: raise AssertionError(what)
def solve(A,b):
    a=[row[:]+[v] for row,v in zip(A,b)]
    n=len(b)
    for i in range(n):
        k=max(range(i,n), key=lambda j:abs(a[j][i]))
        a[i],a[k]=a[k],a[i]
        x=a[i][i]
        a[i]=[q/x for q in a[i]]
        for j in range(n):
            if j!=i:
                a[j]=[r-a[j][i]*s for r,s in zip(a[j],a[i])]
    return [row[-1] for row in a]
def basis(t):
    # residues after removing sqrt(2*t[-1])
    return [Q(1)*prod((x+y) for y in t[:-1])/prod((x-y) for y in t if y!=x) for x in t]
def gram_case(q,n,flat):
    ts=[Q(q+i,q) for i in range(n)]
    # D=q*log(1+1/q) or 0
    mult=[Q(1) if flat else Q(q+1,q)**(q+i) for i in range(n)]
    G=[[1/((x+y)*u*v) for x,u in zip(ts,mult)] for y,v in zip(ts,mult)]
    inverse_norm=sum(solve(G,[Q(1)]*n))
    values=[sum(c*v for c,v in zip(basis(ts[:k]),mult[:k])) for k in range(1,n+1)]
    estimate=sum(2*t*x*x for t,x in zip(ts,values))
    verify(estimate==inverse_norm,'Cauchy inverse vs projection')
    verify(estimate==2*sum(ts) if flat else estimate>2*sum(ts),'edge test')
    for j in range(n):
        c=basis(ts[:j+1])
        for t in ts[:j]:
            verify(sum(u/(s+t) for u,s in zip(c,ts))==0,'residue orthogonality')
        verify(sum(u*v/(s+t) for u,s in zip(c,ts) for v,t in zip(c,ts))==1/(2*ts[j]),'norm')
        # Ensure zero-energy evaluation uses the correct sign, and use a nonnode.
        s=ts[-1]+Q(1,q)
        z=Q(1) if flat else Q(q+1,q)**(q+n)
        residual=z-sum(2*ts[k]*values[k]*sum(u/(v+s) for u,v in zip(basis(ts[:k+1]),ts)) for k in range(j+1))
        more=ts[:j+1]+[s]
        via=prod((s-t)/(s+t) for t in ts[:j+1])*sum(u*v for u,v in zip(basis(more),mult[:j+1]+[z]))
        verify(residual==via,'projection at negative argument')
    return -log(float(1/inverse_norm))
def cheb_rec(n):
    if n==0: return [1]
    p,q=[1],[-1,2]
    for j in range(1,n):
        y=[0]*(j+2)
        for i,x in enumerate(q):y[i]-=2*x;y[i+1]+=4*x
        for i,x in enumerate(p):y[i]-=x
        p,q=q,y
    return q
def square(n):
    c=cheb_rec(2*n)
    c[0]+=1
    verify(all(v%2==0 for v in c),'even coefficients')
    return [v//2 for v in c]
def horner(p,x):
    s=0
    for a in reversed(p):s=s*x+a
    return s
def exact_polys():
    for n in range(1,34):
        t=cheb_rec(n)
        s=square(n)
        conv=[0]*(2*n+1)
        for i,v in enumerate(t):
            for j,u in enumerate(t):
                conv[i+j]+=u*v
        verify(conv==s,'double angle')
        verify(sum(s)==1 and all(v*(-1)**j>0 for j,v in enumerate(s)),'alternation')
        # F(t)=exp(-D*t)/t on total times 1..3, h=1. With matched edge:
        verified=sum(Q(v*n,n+j) for j,v in enumerate(s))
        verify(0<=verified<=1,'endpoint')
        # Stress covariance angular weights
        r=Q(n*n,7)
        verify(15*(Q(1,2)+r/3+2*r*r/45)-2*r*r/3==Q(15,2)+5*r,'spin')
    return 33
def trial(n,diff):
    # diff=trial minus actual. Absolute scale divides out F(1).
    p=square(n)
    with localcontext() as cx:
        cx.prec=2*n+100
        x=(D(diff)/n).exp()
        q=sum(D(j*n)/(n+k)*x**k for k,j in enumerate(p))
        verify(q>0 and (diff>0 or q<=1),'threshold comparison')
        rate=float((1+q).ln()/(4*D(n).sqrt()))
        return dict(n=n,trial_minus_edge=diff,ratio=float(q),root_rate=rate)
def err_control(n):
    p=square(n)
    x=exp(1/n)
    c=sum(abs(v)*x**j for j,v in enumerate(p))
    naive=sum(v*x**j*n/(n+j)*exp(-j/n) for j,v in enumerate(p))
    return dict(n=n,variation=c,direct_float=naive,exact_float=float(sum(Q(v*n,n+j) for j,v in enumerate(p))))

def K(k):
    x,y=1.,sqrt(1-k*k)
    for i in range(12):x,y=(x+y)/2,sqrt(x*y)
    return pi/(2*x)
def quantiles(n,a,b):
    # v=sqrt(a^2+(b^2-a^2)sin^2(theta)), dnu proportional to dtheta/v
    step=pi/2/65536
    node=lambda i:sqrt(a*a+(b*b-a*a)*sin(step*i)**2)
    cdf=[0.]
    for k in range(65536):cdf.append(cdf[-1]+step/node(k+0.5))
    vs=[]
    for i in range(n):
        d=cdf[-1]*(i+0.5)/n
        j=bisect(cdf,d)-1
        vs.append(node(j+(d-cdf[j])/(cdf[j+1]-cdf[j])))
    V=pi*K(a/b)/(b*cdf[-1])
    mu=pi/(2*cdf[-1])
    return vs,V,mu
def logeval(ts,d,kmax):
    # Positive power series, no cancellation. Compute d^k h_k/k! directly.
    row=[1.]+[0.]*kmax
    for i,t in enumerate(ts):
        p=row
        row=[1.]
        for j in range(1,kmax+1):
            row.append(p[j]+t*d/j*(row[-1]+(p[j-1] if i!=len(ts)-1 else 0)))
    return .5*log(2*ts[-1])+log(fsum(row))
def budget(n,D0=1.,a=1.,b=2.):
    # Flat energy model. Use half-times for the square.
    ts,V,mu=quantiles(n,a/2,b/2)
    ld=logeval(ts,D0,320)
    verify(abs(ld-logeval(ts,D0,368))<1e-10,'series convergence')
    rows=[fsum(log((u+v)/abs(u-v)) for v in ts if u!=v) for u in ts]
    logs=[.5*log(2*ts[-1])+r+t*D0+log(2*t/(t+ts[-1])) for r,t in zip(rows,ts)]
    mx=max(logs)
    la=2*(mx+log(fsum(exp(v-mx) for v in logs))-ld)
    response=2*ld-a*D0-log(a)
    return dict(n=n,mu_error=abs(mu-fsum(ts)/n),energy=V,largest_row=max(rows)/n,
                log_TV_upper=la,ratio=response/sqrt(la),target=2*sqrt(b*D0/K(a/b)))
def bessel(n,z,step):
    # Integral K_n(z); endpoint contributions past u=16 negligible for z>=.1
    return step*fsum((.5 if j==0 else 1)*exp(-z*cosh(step*j))*cosh(n*j*step) for j in range(int(16/step)+1))
def read(M,t,step):
    z=t*M
    if M==0:
        S=t**-8
        return S,6*S
    K1,K2=bessel(1,z,step),bessel(2,z,step)
    g=(z*z/2)*K2/t**4
    x=z*K1/K2
    return g*g, g*g*(x*x+3*x+6-z*z)
def vec(M,step=.03125):
    return [v for t in (1.,1.75) for v in read(M,t,step)]
def free_check():
    # 2 time separations, 4 simultaneous constraints. Rounding only in this extra illustration.
    masses=[.72,1.46,2.82,4.15]
    gap=.1
    copies=100
    def phi(xs,step=.03125):
        return [fsum(row) for row in zip(*(vec(x,step) for x in xs))]
    aim=[a+(b-c)/copies for a,b,c in zip(phi(masses),vec(gap),vec(0))]
    m=masses[:]
    for it in range(12):
        dif=[x-y for x,y in zip(aim,phi(m))]
        if max(map(abs,dif))<4e-15:break
        h=.00001
        J=list(zip(*[[ (x-y)/(2*h) for x,y in zip(vec(z+h),vec(z-h))] for z in m]))
        m=[x+y for x,y in zip(m,solve([list(row) for row in J],dif))]
    verify(min(m)>gap,'mass ordering')
    def theory(xs,low,step):
        return [copies*a+b for a,b in zip(phi(xs,step),vec(low,step))]
    first=theory(masses,gap,.015625)
    last=theory(m,0,.015625)
    rel=max(abs(a-b)/a for a,b in zip(first,last))
    verify(rel<1e-11,'coincident free-field data')
    return dict(times=[1.,1.75],scale='4 pi^4',copies=copies,gapped=[gap,masses],gapless=[0,m],relerr=rel,
                observations=first)
def large_z_check():
    w=[]
    for nu in (1,2):
        a=[Q(1)]
        for k in range(1,4):a.append(a[-1]*(4*nu**2-(2*k-1)**2)/(8*k))
        w.append(a)
    r=[]
    for k in range(4):
        r.append(w[0][k]-sum(r[j]*w[1][k-j] for j in range(k)))
    verify(r==[1,Q(-3,2),Q(15,8),Q(-15,8)],'Bessel series')
    return [str(x) for x in r]
if __name__=='__main__':
    cases=[(q,n,d) for q,n in [(4,5),(10,8),(24,8),(113,6),(1009,4)] for d in [True,False]]
    result=dict(gram_exact=[gram_case(*p) for p in cases],coefficient_checks=exact_polys(),
                comparisons=[trial(n,k) for k in [-1,0,1] for n in [8,32,128,256]],
                rounding=[err_control(n) for n in (4,8,12,16,32)],
                cost=[budget(n) for n in (16,64,256,1024)],
                ratio_series=large_z_check(),free_example=free_check())
    print(json.dumps(result,indent=2,sort_keys=True))

