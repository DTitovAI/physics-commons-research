"""Finite coherent-state tests. Run with python3 -I -B check.py."""
from cmath import exp as ce
from math import exp, sqrt, cos, pi, log1p, expm1
from itertools import product

def gram(x,y):
    return ce(-abs(x-y)**2/2+1j*(x.conjugate()*y).imag)

def real(x):
    assert abs(x.imag)<1e-8
    return x.real

def close(x,y,tol=1.e-9):
    assert abs(x-y)<tol*max(1.,abs(y)),(x,y)

def test(b,c,ws,eta,drive,z=1.,triple=False):
    # Evaluate signal, preparation record and final beam-splitter record
    # directly. The feedback displacement is applied after label measurement.
    m=len(c)
    I=range(m)
    pairs=list(product(I,I))
    mean=lambda x:sum(x)/len(ws)
    alpha=[sqrt(eta)*x for x in b]
    Z=real(sum(c[i].conjugate()*c[j]*gram(alpha[i],alpha[j]) for i,j in pairs))
    h=lambda y:sum(c[i].conjugate()*gram(x,y) for i,x in enumerate(alpha))/sqrt(Z)
    number=real(sum(c[i].conjugate()*c[j]*gram(alpha[i],alpha[j])*
                    alpha[i].conjugate()*alpha[j] for i,j in pairs))/Z
    def phase(i,w,sign=1):
        return ce(1j*sign*(b[i].conjugate()*w).imag)
    def component(w):
        x=[v+w for v in b]
        f=[h(sqrt(eta)*v) for v in x]
        d=[c[i]*phase(i,w,-2)*phase(i,w) for i in I]
        prob=cnt=fid=0j
        for i,j in pairs:
            t=d[i].conjugate()*d[j]*gram(sqrt(drive)*b[i],sqrt(drive)*b[j])
            if i!=j:t*=z
            prob+=t*gram(x[i],x[j])
            cnt+=t*gram(x[i],x[j])*eta*x[i].conjugate()*x[j]
            fid+=t*f[i].conjugate()*f[j]*gram(sqrt(1-eta)*x[i],sqrt(1-eta)*x[j])
        assert -1e-10<=real(fid)<=real(prob)+1e-10
        return real(prob),real(cnt),real(fid)
    for i,j in pairs:
        for k in range(3 if triple else 1):
            for l in range(k+1):
                func=lambda w:w.real**l*w.imag**(k-l)
                close(mean(phase(i,w,2)*phase(j,w,-2)*func(w) for w in ws),
                      mean(func(w) for w in ws) if i==j else 0.)
    P,C,F=zip(*(component(w) for w in ws))
    close(mean(P),1.)
    M=mean(abs(w)**2 for w in ws)
    if triple:
        close(mean(abs(w)**2*p for w,p in zip(ws,P)),M)
        close(mean(C),eta*(sum(abs(x*y)**2 for x,y in zip(b,c))+M))
    Q=component(0.)[2]
    assert mean(F)+1e-10>=max(sqrt(Q)-sqrt(m*M),0)**2
    return number,mean(C),mean(F)

G,kappa,Gamma,eta,R,Delta=1.,1.e-6,1.e-4,.99999,30.,20.
T=R/(G-kappa*R/2)
drive=kappa*T/3
K=drive+1-eta
z=exp(-Gamma*T)
delta=3*exp(-eta*Delta**2/2)
W=pi/(2*Delta)
f1=z*exp(-6/Delta**2)*max(0.,exp(-K*R*R/2)-delta)**2/(1+delta)
f4=z/(1+delta)*max(0.,exp(-(K*R*R+W**2)/2)*cos((1-eta)*R*W)
                    -3*exp(-eta*(Delta-W)**2/2))**2
b=[-30.,-10.,10.,30.]
c=[ce(1j*t)/2 for t in (0.7,2.,-.71,1.15)]
w=[1j*pi*(j-1.5)/(4*Delta) for j in range(4)]
n,nout,F=test(b,c,w,eta,drive,z)
close(n,499.995)
assert min(f1,f4)>.96 and F>=f4
print("Four branches. target n %.6f, output n %.6f, T %.6f"%(n,nout,T))
print("Radial lower %.8f, grid lower %.8f, grid F %.8f"%(f1,f4,F))

# Use a deliberately non-orthogonal, non-collinear constellation so both
# the Weyl phase and the difference between the two measures matter.
for scale in (1.,12.):
    b=[scale*v for v in (.2+.1j,1.6-.7j,-.4+1.7j)]
    c=[(.3+.4j),.5j,-sqrt(.5)]
    u=[.25j*pi/(b[i]-b[j]).conjugate() for i in range(3) for j in range(i)]
    ws=[sum(a*t for a,t in zip(u*3,s)) for s in product((-1,1),repeat=9)]
    close(sum(abs(w)**2 for w in ws)/512,3*sum(abs(x)**2 for x in u))
    n,no,F=test(b,c,ws,1-.021/scale**2,.01/scale**2,triple=True)
    print("Sign readout scale %g, target %.6f, output %.6f, F %.8f"%(scale,n,no,F))
    if scale==1.:
        assert abs(sum(ce(1j*((b[0]-b[1]).conjugate()*w).imag) for w in ws)/512)>.01

# Angular mean of the coherent ket on a circle in a truncated Fock basis.
# This tests the rotation identity only. A circle is not the radial POVM.
for r in (.12,1.3):
    for k in range(1,20):
        close(sum((r*ce(2j*pi*j/64))**k for j in range(64))/64,0.)
for d in (1,2,4):
    n=2*d
    close(4/(n+2)/(1/n-2/(n+2)+1/(n+4)),2*d*(d+2))

for R in (2.,5.,10.,30.):
    kappa=.12/R**3
    eta=1-.02/R**2
    ts=-2*log1p(-kappa*R/2)/kappa
    J=sum((2*(-expm1(-kappa*ts*(j+.5)/20000/2))/kappa)**2
          for j in range(20000))*ts/20000
    assert J>R**3/3
    lam=exp(-2*kappa*J-2*(1-eta)*R**2)
    N,no,F=test([-R,R],[1/sqrt(2)]*2,[1j*pi/(8*R),-1j*pi/(8*R)],eta,kappa*J/R**2)
    upper=(1+exp(-eta*R**2/2))**2*(1+lam)/2
    assert F<=upper+1.e-9
    print("R %g, Fourier F %.8f, converse upper %.8f"%(R,F,min(1.,upper)))
print("PASS")
