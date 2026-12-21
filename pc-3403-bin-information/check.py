"""Finite checks of PC-3403. Python standard library. No external inputs."""
from math import exp, log, sqrt, sin, cos, pi, erfc, fsum
from itertools import product
assert __debug__
def command(p,q,k):
    d=2*q*(1-q)
    u=k if not d else k*min(1.,max(0.,p/d-1))
    return u,d
def L(p,q):return p+sqrt(p*sqrt(q*(1-q)))
def test():
    # Classical diagonal blocks conditioned on the sign, then a Gaussian
    # quadrature in the informative direction. Retain correlated starts.
    k=3.
    cases=0
    err=0.
    for h,kap,r in product((.12,.74),(.25,1.),(0.,.35,1.)):
        m=2*sqrt(kap*h)*r
        inc=2*kap*h*r*r
        rows=[]
        step=1/32
        for j in range(-448,449):
            z=j*step
            a,b,c=[step*exp(-.5*(z-mu)**2)/sqrt(2*pi) for mu in (m,-m,0)]
            assert (c*exp(-2*kap*h))**2 <= a*b*(1+1e-12)
            rows.append((a,b))
        aff=fsum(sqrt(a*b) for a,b in rows)
        assert abs(aff-exp(-inc))<1e-13
        if m>0:assert abs(aff-exp(-2*inc))>1e-5
        for q,x,y in product((0.,.001,.2,.5,.8,.999,1.),(0.,.14,.5,1.),(0.,.4,.91,1.)):
            # x and y are the conditional probabilities of mismatch given + and -.
            p=q*x+(1-q)*y
            u,d=command(p,q,k)
            g=exp(-u*h)
            xx=g*x+(1-g)*(1-q)
            yy=g*y+(1-g)*q
            M=0.; V=0.; A=0.
            for a,b in rows:
                z=q*a+(1-q)*b
                q1=q*a/z
                p1=q1*xx+(1-q1)*yy
                M+=z*p1
                V+=z*L(p1,q1)
                A+=z*sqrt(q1*(1-q1))
            err=max(err,abs(M-(g*p+(1-g)*d)),abs(A-sqrt(q*(1-q))*exp(-inc)))
            c=min((1-exp(-k*h))/2,(1-exp(-inc/2))/(1+sqrt(2)))
            assert V<=(1-c)*L(p,q)+2e-9
            assert M<=exp(-k*h)*p+2*(1-exp(-k*h))*d+1e-12
            cases+=1
    assert err<1e-8
    print("Gaussian posterior and Lyapunov tests",cases,"maximum error < 1e-8")
def rotations():
    h=.25; kappa=1.; k=4.; n=4096
    for f in (0.,.25,.5,1.,1.5,2.):
        phase=2*pi*f
        xs=[(i+.5)*phase/n for i in range(n)]
        v=(fsum(cos(x) for x in xs)/n)**2+(fsum(sin(x) for x in xs)/n)**2
        sinc=sin(phase/2)/(phase/2) if phase else 1.
        assert abs(v-sinc*sinc)<3e-8
        rate=min(k,2*kappa*sinc*sinc)
        t=5.
        err=.5*erfc(sqrt(t*rate))
        if f in (1.,2.):assert abs(err-.5)<1e-12
        print("rotations/bin %.2f  exponent %.8f  testing floor at t=5 %.8f"%(f,rate,err))
    for h in (.3,1.):
        for j in (1,3,7,29,128):
            xs=[((j+(i+.5)/n)*h)**2 for i in range(n)]
            z=h*abs(complex(fsum(cos(x) for x in xs),fsum(sin(x) for x in xs)))/n
            assert z<=1/(j*h)+1e-7
    print("chirp partial integral tests passed")
if __name__=="__main__":
    test();rotations()
