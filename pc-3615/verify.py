"""Reproducible finite checks of the exterior-channel bounds. Python 3.10+, NumPy 2."""
import numpy as np
from numpy.linalg import eigvalsh, norm
from math import pi
if not __debug__: raise RuntimeError("Enable assertions")

def band(x, n, extra, strength, loss):
    """Squared scattering difference and extinction per x^2, c=R=1.
    Passive Lorentz sphere, e^{-i omega t}, outgoing Hankel of first kind.
    A high-order downwards start is checked by increasing the truncation."""
    ref=np.sqrt(1+strength/(1-x*x-1j*loss*x))
    z=ref*x
    D=np.zeros_like(z)
    deriv={}
    for j in range(n+extra,0,-1):
        D=j/z-1/(D+j/z)
        if j<=n+1:deriv[j-1]=D
    prev=-1j*np.exp(1j*x)
    cur=-(1+1j/x)*np.exp(1j*x)
    ext=np.zeros_like(x)
    sca=ext.copy()
    first=ext.copy()
    for l in range(1,n+1):
        for kk,y in enumerate((deriv[l]/ref,ref*deriv[l])):
            t=y+l/x
            q=(t*cur.real-prev.real)/(t*cur-prev)
            ev=1-2*q
            assert np.max(abs(ev))<1+3e-10
            ext+=4*(2*l+1)*q.real
            sca+=(2*l+1)*abs(ev-1)**2
            if l==1 and kk==0:first=abs(ev-1)**2
        prev,cur=cur,(2*l+1)/x*cur-prev
    assert np.min(ext-sca)>-1e-9
    return np.array([ext,sca,first])/x**2

def frequency_integral(strength,loss,node_count,pad):
    # Gauss-Legendre on short panels. The very low and high tails are NOT added.
    nodes,weights=np.polynomial.legendre.leggauss(node_count)
    v=np.zeros(3)
    out=[]
    for lo,hi,num in [(.001,.5,5),(.5,2.,36),(2.,4.,10),(4.,8.,12),
                      (8.,16.,16),(16.,32.,32),(32.,64.,64),(64.,128.,128)]:
        step=(hi-lo)/num
        x=(lo+step*(np.arange(num)[:,None]+.5*(nodes+1))).reshape(-1)
        wt=np.tile(.5*step*weights,num)
        n=int(hi+5*hi**(1/3)+pad)
        v+=band(x,n,40+pad,strength,loss)@wt
        if hi>=8:out.append(v.copy())
    return np.array(out)/(4*pi*strength/3)

def spheres():
    for f,g in ((.8,.27),(2.3,.5)):
        low=frequency_integral(f,g,12,9)
        high=frequency_integral(f,g,22,15)
        assert np.max(abs(low-high))<1e-6
        assert np.all(np.diff(high[:,0])>0)
        assert .98<high[-1,0]<1 and 0<high[-1,2]<high[-1,1]<high[-1,0]
        print(f"Lorentz strength {f:g}, damping {g:g}, c=R=1")
        print("Cumulative extinction / budget, cutoffs 8,16,32,64,128:",
              *(f'{x:.7f}' for x in high[:,0]))
        print(f"Scattering / budget {high[-1,1]:.7f}, one electric dipole channel {high[-1,2]:.7f}")
    print("Lossy Maxwell sphere partial-wave and quadrature checks PASS")

def angular():
    # Weighted angular quadrature with both transverse polarizations.
    # Construct PSD blocks with exactly the specified integrated real diagonal.
    rng=np.random.default_rng(2818)
    for n in (3,8,18):
        w=rng.uniform(.1,1.,n);w*=4*pi/sum(w)
        for _ in range(50):
            blocks=[]
            for weight in w:
                a=rng.uniform(-1,1)
                h=np.array([[1,1j*a],[-1j*a,1]])
                U=np.linalg.qr(rng.normal(size=(5,2))+1j*rng.normal(size=(5,2)))[0]
                blocks.append(U @ np.linalg.cholesky(weight*h).conj().T)
            T=np.hstack(blocks)
            K=T.conj().T@T
            assert abs(np.trace(K)-8*pi)<2e-12
            u=rng.normal(size=2*n)+1j*rng.normal(size=2*n)
            u=u/norm(u)
            # u is in the orthonormal quadrature basis, so weight enters via sqrt(w).
            budgets=[]
            for j,weight in enumerate(w):
                uj=u[2*j:2*j+2]
                M=np.outer(uj,uj.conj()).real
                ev=np.maximum(eigvalsh(M),0)
                budgets.append(np.sqrt(weight)*np.sqrt(ev).sum())
            cap=sum(budgets)**2
            assert norm(T@u)**2 <= cap+1e-11 and cap<=8*pi+1e-11
            # An arbitrary two-beam family, majorized by a real block multiplier.
            A=rng.normal(size=(2*n,2))+1j*rng.normal(size=(2*n,2))
            W=np.repeat(rng.uniform(.1,2.,n),2)
            A/=norm(A/np.sqrt(W[:,None]),2)
            assert norm(T@A)**2 <= 2*(w@W[::2])+1e-10
    # Detect the factor two for circular polarization at one angular pixel.
    K=np.array([[1,1j],[-1j,1]])
    u=np.array([1,-1j])/np.sqrt(2.)
    assert abs(np.vdot(u,K@u)-2.)<1e-12
    print("150 polarization and two-beam checks, circular factor and trace PASS")

def convention():
    rng=np.random.default_rng(3615)
    for n in (2,7,19):
        for k in (.3,1.0,7.1):
            u=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
            s=u @ np.diag(np.linspace(.05,.98,n))
            t=(s-np.eye(n))/2
            d=s-np.eye(n)
            q=d.conj().T@d+np.eye(n)-s.conj().T@s
            sigma=-2*pi/k**2*np.trace(t).real
            assert norm(q+2*(t+t.conj().T))<1e-12
            assert abs(np.trace(q)-2*k*k/pi*sigma)<1e-12
            assert eigvalsh(q)[0]>=-1e-12
    print("Nine Waterman convention and passivity checks PASS")

if __name__=="__main__":
    convention()
    spheres()
    angular()
