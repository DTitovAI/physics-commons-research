"""Independent instantaneous tests using NumPy. No simulation data."""
import numpy as np
from numpy import sin,cos,pi,mean
from numpy.polynomial import Polynomial as Poly
from numpy.polynomial.legendre import leggauss

def check(a,b,tol=1e-9):
    err=np.max(np.abs(a-b))
    assert err<tol*(1+np.max(np.abs(b))), (a,b)
    return err

def local():
    # A periodic continuation in y with zero wall velocity, weight and
    # normal weight derivative. Only interior instantaneous data are used.
    n=40
    x,y,z=np.meshgrid(np.arange(n)*2*pi/n,np.arange(n)*2*pi/n,
                      np.arange(n)*2*pi/n,indexing="ij")
    def d(f,j):
        if f.shape[j]==1:return np.zeros_like(f)
        v=[1]*3
        v[j]=n
        freq=1j*np.fft.fftfreq(n)*n*(pi if j==1 else 1)
        return np.fft.ifft(np.fft.fft(f,axis=j)*freq.reshape(v),axis=j).real
    def lap(f):return sum(d(d(f,j),j) for j in range(3))
    def adv(v,f):return sum(v[j]*d(f,j) for j in range(3))
    def bar(f):return mean(f,axis=2,keepdims=True)
    psi=.13*(1-cos(y))*sin(x)*(.5+cos(z))
    phi=.21*(1-cos(y))*cos(x-z)
    v=np.array([d(psi,1),-d(psi,0)+d(phi,2),-d(phi,1)])
    check(sum(d(v[j],j) for j in range(3)),0.)
    q=v-mean(v,axis=3,keepdims=True)
    # Channel y = y_grid/pi - 1. The unused xz entry is zero.
    c=1.7*np.exp(.23*sin(z)*cos(y)+.28*cos(x-z)+.17*sin(x+y))
    xy=.15*sin(x+z)
    yz=.11*cos(z-y)
    tr=c+3.3+.23*cos(x)*cos(z)
    lam=(1+.03*(tr-3))/9
    kappa=.004
    mask=(1-cos(y))**2*(1+.15*cos(x+y))
    wt=1+.32*cos(x-2*z)+.1*sin(z)
    chi=mask*wt
    chit=mask*(.13*sin(x-2*z)+.14*sin(y))
    def avg(f):return bar(wt*f)/bar(wt)
    b=np.exp(avg(np.log(c)))
    L=np.log(c/b)
    j=(c-b-b*L)/2
    check(bar(chi*L),0.)
    off=xy*d(v[1],0)+yz*d(v[1],2)
    ct=2*(c*d(v[1],1)+off)-lam*(c-1)+kappa*lap(c)-adv(v,c)
    # Direct derivative using a centered change in both field and window.
    def storage(t):
        ct1=c+t*ct
        w1=wt+t*(.13*sin(x-2*z)+.14*sin(y))
        geom=np.exp(bar(w1*np.log(ct1))/bar(w1))
        return mean((chi+t*chit)*(ct1-geom)/2)
    dt=2.e-5
    direct=(storage(dt)-storage(-dt))/(2*dt)
    W=mean(chi*(c-b)*d(q[1],1))
    base=2*mean(chi*j*d(bar(v[1]),1))
    shear=mean(chi*(1-b/c)*off)
    move=mean(j*(chit+adv(v,chi)+kappa*lap(chi))-.5*chi*L*adv(q,b))
    diff=kappa/2*mean(chi*b*sum(d(L,k)**2 for k in range(3)))
    relax=.5*mean(chi*lam*(c-b)*(1-1/c))
    lhs=direct
    rhs=W+base+shear+move-diff-relax
    print("budget per unit volume, dJ/dt %.8g, discrepancy %.3g"%(lhs,check(lhs,rhs)))
    print("W,mean,shear,motion,diffusion,relaxation",*(round(float(v),8) for v in (W,base,shear,move,diff,relax)))
    assert min(map(abs,(W,base,shear,move,diff,relax)))>1.e-7
    omitted=abs(mean(.5*chi*L*adv(q,b)))
    assert omitted>1.e-6
    print("discrepancy if reference transport is dropped %.6g"%omitted)
    # Two-sample example with signed relaxation. Both c are below 1.
    cc=np.array([.25,.81])
    bb=np.exp(mean(np.log(cc)))
    zz=np.array([1.,1000.])
    ll=(1+.03*(cc+1+zz-3))/9
    rr=mean(ll*(cc-bb)*(1-1/cc))/2
    assert rr<0 and mean((cc-bb)*(1-1/cc))>0
    print("signed relaxation in a separate pair %.7g"%rr)

def modal():
    # kx=1. Manufacture an exact 2D Stokes solution with only yy input.
    y,w=leggauss(44)
    Y=Poly([0.,1.])
    a=1-Y*Y
    g=a**2*(1+.23*Y)
    h=[g.deriv(),-1j*g,Poly([0])]
    p=-1j*(g.deriv(3)-g.deriv())
    stress=1j*(g.deriv(3)-2*g.deriv()+g.integ())
    hp=np.array([f(y) for f in h])
    nd=lambda b:float(np.sqrt(np.sum(w*np.abs(b)**2)))
    def gradients(vec,k):
        u=np.array([f(y) for f in vec])
        dy=np.array([f.deriv()(y) for f in vec])
        return np.stack((1j*u,dy,1j*k*u),axis=1)
    base=nd(gradients(h,0))**2
    check(np.sum(w*stress(y)*np.conj(h[1].deriv()(y))),base)
    print("mode k, error/k, normal correction/k^2, mixed pairing/k")
    for k in (.3,.15,.075,.0375):
        vec=[]
        for m in range(7):
            f=a**2*Y**m
            vec.append([f.deriv(),-1j*f,Poly([0])])
            t=a*Y**m
            vec.append([-k*t,Poly([0]),t])
        G=np.stack([gradients(v,k) for v in vec])
        check(G[:,0,0]+G[:,1,1]+G[:,2,2],0.)
        A=np.einsum("mijy,nijy,y->mn",G.conj(),G,w)
        F=np.einsum("my,y,y->m",G[:,1,1].conj(),stress(y),w)
        sol=np.linalg.solve(A,F)
        GH=np.einsum("n,nijy->ijy",sol,G)
        err=nd(GH-gradients(h,k))
        eta=(k*nd(p(y))+k*k*nd(hp))/np.sqrt((pi/2)**2+k*k)
        assert err<=eta+1.e-10
        change=nd(GH)**2-base
        check(change,err**2-k*k*nd(hp)**2)
        mixed=np.real(sum(np.sum(w*(GH[j,2]+GH[2,j]).conj()*1j*hp[j]) for j in range(2)))
        assert abs(mixed-k*nd(hp)**2)<=k*nd(hp)*eta/np.sqrt((pi/2)**2+k*k)+1.e-10
        print("%.5f %.8g %.8g %.8g"%(k,err/k,change/k**2,mixed/k))
    assert mixed>0 and abs(change)>1.e-7
    print("predicted mixed limit %.8g"%nd(hp)**2)

if __name__=="__main__":
    local()
    modal()
    print("PASS")
