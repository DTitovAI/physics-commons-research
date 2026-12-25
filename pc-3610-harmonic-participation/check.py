"""Direct two-population solve versus projections and uniform lower estimates."""
from math import sqrt

g,d=1.,.5
def params(z):
    a=1-z*z-1j*g*z
    p=1/(a-1j*d*z)
    m=1/(a+1j*d*z)
    return (p+m)/2,(p-m)/2,1/a

def direct(N,z):
    # Fractions, per-particle displacements and row coefficients of the physical system
    h=sqrt(N-1)
    r=(h,-1/h)
    w=(1/N,(N-1)/N)
    def solve(t,f):
        L=[[(1-t*t-1j*g*t)*(i==j)-1j*d*t*(r[i]+r[j])*w[j]
             for j in range(2)] for i in range(2)]
        (a,b),(c,e)=L
        return ((e*f[0]-b*f[1])/(a*e-b*c),(a*f[1]-c*f[0])/(a*e-b*c))
    x=solve(z,[1,1])
    y=solve(2*z,[-v*v for v in x])
    u=solve(3*z,[-v**3-2*v*t for v,t in zip(x,y)])
    return tuple(sum(a*b for a,b in zip(w,vec)) for vec in [x,y,u])

def projected(N,z):
    r=(N-2)/sqrt(N-1)
    a,b,_=params(z)
    c,e,_=params(2*z)
    f,h,_=params(3*z)
    s,t=a*a+b*b,2*a*b+r*b*b
    j,k=c*s+e*t,e*s+c*t
    p,q=f*a+h*b,f*b+h*a+r*h*b
    return a,-c*s-e*t,p*(2*j-s)+q*(2*k-t)

def scale(z):
    b=params(z)[1]
    c,e,_=params(2*z)
    h=params(3*z)[1]
    return -e*b*b,h*b**3*(2*c-1)

if __name__=='__main__':
    err=0
    for N in [2,3,11,100,10**4,10**8,10**12]:
        for z in [0,1j,.01,10,1+2j]+[.5+i/256 for i in range(385)]:
            pred=projected(N,z)
            test=direct(N,z)
            err=max(err,max(abs(x-y)/max(1,abs(y)) for x,y in zip(test,pred)))
        assert max(abs(v-1) for v in (direct(N,0)[0],-direct(N,0)[1],direct(N,0)[2]))<1e-12
    print('2730 direct comparisons, worst scaled discrepancy %.3g'%err)
    assert err<1e-9
    print('N, sampled min |SH|, min |TH|, max normalized discrepancies from the two limits')
    grid=[.5+i/256 for i in range(385)]
    for N in [10**6,10**12,10**18,10**24]:
        r=(N-2)/sqrt(N-1)
        u=[direct(N,z)[1:] for z in grid]
        dif=[max(abs(val[i]/(r**(i+1)*scale(z)[i])-1)
                 for val,z in zip(u,grid)) for i in range(2)]
        print('%d %.6g %.6g %.5g %.5g'%(N,min(abs(v[0]) for v in u),min(abs(v[1]) for v in u),*dif))
    assert max(dif)<1e-6
    im=direct(10**18,1j)
    print('At i, SH %.7g, TH %.7g; static values -1, 1'%(im[1].real,im[2].real))
    assert im[1].real>1 and im[2].real<-1
    print('PASS: internal floating-point checks')

def residual_test(L,beta):
    # Three populations with a component outside the two driven linear modes.
    eps=L**(-beta)
    wt=[eps,(1-eps)/2,(1-eps)/2]
    def mean(x):
        return sum(a*b for a,b in zip(x,wt))
    sd=sqrt(eps*L*L+1-eps-(eps*L)**2)
    r=[(x-eps*L)/sd for x in [L,1,-1]]
    m3=mean([x**3 for x in r])
    m4=mean([x**4 for x in r])
    errs=[]
    for z in [.5,1,2,1j]:
        a,b,_=params(z)
        c,e,o=params(2*z)
        f,h,_=params(3*z)
        y=[(a+b*x)**2 for x in r]
        u,v=mean(y),mean([t*x for t,x in zip(y,r)])
        R=[o*t+(c-o)*(u+v*x)+e*(v+u*x) for t,x in zip(y,r)]
        third=mean([(f+h*x)*(a+b*x)*(2*q-t) for x,q,t in zip(r,R,y)])
        s,t=a*a+b*b,2*a*b+m3*b*b
        base=(f*a+h*b)*((2*c-1)*s+2*e*t)+(f*b+h*a+m3*h*b)*(2*e*s+(2*c-1)*t)
        extra=h*b**3*(2*o-1)*(m4-1-m3*m3)
        errs.append(abs(third-base-extra)/max(1,abs(third)))
    return max(errs)

if __name__=='__main__':
    emax=max(residual_test(L,beta) for L in [10.,100.,1e4,1e8]
             for beta in [2.125,2.9,3.,3.5,3.95])
    assert emax<1e-9
    print('80 checks outside the driven linear subspace, max scaled error %.3g'%emax)
    print('PASS: third harmonic orthogonal contribution')
