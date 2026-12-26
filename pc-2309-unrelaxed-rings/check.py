"""Independent finite comparisons on the unit sphere. Python 3 standard library."""
from math import (log,log1p,exp,pi,sqrt,cos,sin,atanh,acos,gamma,lgamma,
                  gcd,lcm,fsum,dist,isclose)
from cmath import exp as cexp
from fractions import Fraction
from itertools import groupby

c0=sqrt(2*pi*sqrt(3))
q=exp(-pi*sqrt(3))
c=log1p(q)
star=fsum(d*log1p(-(-q)**d) for d in range(1,30))
BHS=2*log(2)+.5*log(2/3)+3*(.5*log(pi)-lgamma(1/3))
def S(m,y):
    return (m-y)**2/(4*y**(1/3)*m**(2/3))
def runs(m):
    i=0
    for a,g in groupby(m):
        j=i+len(list(g))
        yield i,j,a
        i=j
def make(n):
    th=acos(1-2/n)
    k=max(1,round((pi-2*th)*sqrt(n)/c0))
    h=(pi-2*th)/k
    Y=[n*sin(h/2)*sin(th+(i+.5)*h) for i in range(k)]
    assert abs(fsum(Y)+2-n)<1.e-8
    w=max(20,round(.65*n**(1/3)))
    back=[]
    costs={}
    for i,y in enumerate(Y):
        u=max(1,round(y))
        best=min(costs,key=costs.get) if i else 0
        out={}
        prev={}
        for m in range(max(1,u-w),u+w+1):
            f=costs[best]+c*(y+Y[i-1])/2 if i else 0
            b=best
            if m in costs and costs[m]<=f:
                f,b=costs[m],m
            out[m]=f+S(m,y)
            prev[m]=b
        back.append(prev)
        costs=out
    z=min(costs,key=costs.get)
    m=[]
    for r in back[::-1]:
        m.append(z)
        z=r[z]
    m.reverse()
    diff=n-2-sum(m)
    orig=diff
    while diff:
        s=1 if diff>0 else -1
        candidates=[]
        def offer(i,j,v):
            change=(j-i)*(v-m[i])
            if v>=1 and 0<s*change<=abs(diff):
                score=fsum(S(v,Y[t])-S(m[t],Y[t]) for t in range(i,j))
                candidates.append((score/abs(change),i,j,v,change))
        for i,j,a in runs(m):
            offer(i,j,a+s)
            if j-i>1:
                if i: offer(i,i+1,m[i-1])
                if j<k: offer(j-1,j,m[j])
        if not candidates:
            for i,j,a in runs(m):
                if j-i>=2: offer(i,i+1,a+s)
        _,i,j,v,change=min(candidates)
        m[i:j]=[v]*(j-i)
        diff-=change
    assert min(m)>0 and sum(m)==n-2
    return m,Y,orig
def energy(m,direct=False,drop_gcd=False):
    n=sum(m)+2
    mass=0
    total=[]
    rows=[]
    pts=[]
    def g(t):
        return 0 if t==.5 else (t-.5)*log((2*t-1)/(n-1))
    phase=Fraction(0)
    for a in [1]+m+[1]:
        t=mass+a/2
        z=(2*t-n)/(n-1)
        total.append(-a/2*(log(a)+g(t)+g(n-t)))
        if 0<mass<n-1:
            if rows: phase+=Fraction(1,2*lcm(a,rows[-1][0]))
            xi=atanh(z)
            for b,x,p in rows:
                l=lcm(a,b)
                angle=float((l*(phase-p))%1)
                total.append(-(1 if drop_gcd else gcd(a,b))*log(abs(1-cexp(complex(-l*(xi-x),2*pi*angle)))))
            rows.append((a,xi,phase))
        if direct:
            for j in range(a):
                u=2*pi*(float(phase)+j/a)
                pts.append((sqrt(1-z*z)*cos(u),sqrt(1-z*z)*sin(u),z))
        mass+=a
    val=fsum(total)
    if direct:
        exact=-fsum(log(dist(P,Q)) for i,P in enumerate(pts) for Q in pts[:i])
        assert abs(val-exact)<2.e-9
        return abs(val-exact)
    return val
if __name__=='__main__':
    assert __debug__
    Y=c0/2
    v=c0*c0/2
    C=1.5*c**(2/3)/24**(1/3)/c0*(Y*v*v)**(1/3)*gamma(2/3)*gamma(5/6)/gamma(1.5)
    assert (8*c*pi*pi/sqrt(3))**(1/3)<.6
    C1=C*(1+2*star/c)/3
    assert abs(C1-.026225)<1.e-6
    b=sqrt(3)/2
    f=-.25*log(pi*b)+pi*b/12-fsum(log1p(-(-q)**j) for j in range(1,30))
    assert abs(f-BHS/2)<1.e-13
    tests=[[1],[1,1,1],[12,12,12,12],[4,6,4,5,5,6],[1,2,7,8,9,7,8,11,4,1]]
    tests.extend(make(t)[0] for t in [17,81,175,433])
    print('direct chord vs ring tests',len(tests),'all within 2e-9')
    for pop in tests: energy(pop,True)
    assert abs(energy(tests[2])-energy(tests[2],drop_gcd=True))>1.e-3
    print('missing gcd changes the four-ring energy by more than 1e-3')
    print('c_step %.10f  c_seam %.10f  C1 %.10f'%(c,star,C1))
    print('N rings initial_residual (E-B)/N^(2/3) (E-B-local)/N^(2/3)')
    for n in (600,2400,9600,38400,153600,614400):
        m,y,res=make(n)
        cost=fsum(S(a,b) for a,b in zip(m,y))+star*fsum((y[i]+y[i-1])/2 for i in range(1,len(y)) if m[i]!=m[i-1])
        excess=fsum([energy(m),-(.25-.5*log(2))*n*n,n*log(n)/4,-BHS*n/2])
        print(n,len(m),res,'%.7f %.7f'%(excess/n**(2/3),(excess-cost)/n**(2/3)))
