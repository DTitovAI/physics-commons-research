"""Floating-point controls separate from the proofs. Requires NumPy.
First evolve the finite cell with viscosity one. Then test the flux variation
under a three-dimensional incompressible Euler tangent on a Fourier grid.
"""
import numpy as np
from math import comb

if not __debug__:
    raise SystemExit('enable assertions')


def viscous(T,cut,steps):
    n=8
    z=1/n
    r=np.array([-1.,-.5,0.,.5,1.])[...,None,None,None]
    freq=np.arange(-cut,cut+1)
    x=freq[:,None]
    y=freq[None,:]+z
    d=x*x+y*y
    u=np.zeros((5,2,2*cut+1,2*cut+1))
    u[:,0,cut,cut]=1.
    for i in [-1,1]:
        for j in [-1,1]:
            u[:,1,cut+i,cut+j]=-j/8
    weight=np.array([(-1)**j*comb(4,j)/16 for j in range(5)])
    def drift(s,a):
        b=np.zeros_like(a)
        b[...,1:,:]+=y*a[...,:-1,:]/2
        b[...,:-1,:]-=y*a[...,1:,:]/2
        b[...,1:]+=x*a[...,:-1]/2
        b[...,:-1]-=x*a[...,1:]/2
        return -4*r*np.exp(-n*n*s)*b
    def rhs(s,a):
        t=drift(s,a)
        c=a[:,:,cut,cut]
        v=t[:,:,cut,cut]
        # Opposite signs change only the mixed product at each r.
        # 2*(c0*v1+c1*v0)/2 is their instantaneous input difference.
        j=weight@(c[:,0]*v[:,1]+c[:,1]*v[:,0])
        return t-n*n*d*a,j
    dt=T/steps
    IJ=0.
    for i in range(steps):
        t=i*dt
        k1,f1=rhs(t,u)
        k2,f2=rhs(t+dt/2,u+dt*k1/2)
        k3,f3=rhs(t+dt/2,u+dt*k2/2)
        k4,f4=rhs(t+dt,u+dt*k3)
        u=u+(dt/6)*(k1+2*k2+2*k3+k4)
        IJ+=dt*(f1+2*f2+2*f3+f4)/6
    val=rhs(T,u)[1]
    return np.array([val/T**3,4*IJ/T**4])


def cell():
    expected=137/2048
    error=np.inf
    print("Viscous cell at n=8. Target common limit",expected)
    for t in [.0005,.00025,.000125,.0000625,.00003125]:
        a=viscous(t,6,48)
        b=viscous(t,10,96)
        assert np.max(abs(a-b))<2e-6
        assert np.all(b>0)
        err=np.max(abs(b-expected))
        assert err<error
        error=err
        print('t=%.9f  J_gap/t^3=%.9f  4*I_gap/t^4=%.9f'%(t,b[0],b[1]))
    assert error<.001


def grid():
    # Solenoidal trigonometric field with modes |k|<=3 on a 17^3 grid.
    N=17
    k=np.array(np.meshgrid(*([np.fft.fftfreq(N,d=1/N)]*3),indexing="ij"))
    k2=(k*k).sum(axis=0)
    axes=(-3,-2,-1)
    def fft(u):return np.fft.fftn(u,axes=axes)
    def ifft(u):return np.fft.ifftn(u,axes=axes).real
    def project(a):
        return a-k*(k*a).sum(axis=0)/np.maximum(k2,1.)
    def grad(u):return ifft(1j*k[None]*fft(u)[:,None])
    a=fft(np.random.default_rng(714).standard_normal((3,N,N,N)))
    v=ifft(project(a)*((k2>0)&(k2<=9)))*6
    acc=(grad(v)*v[None]).sum(axis=1)
    euler=-ifft(project(fft(acc)))
    material=acc+euler  # Dv = partial_t v + v.grad v = -grad p
    # Smooth Gaussian multiplier here, for the identity only.
    m=np.exp(-k2/4)
    def flux(w):
        return ((grad(ifft(m*fft(w)))*w[None]*w[:,None]).sum(axis=(0,1))).mean()
    # Differentiate the cubic form exactly by centered polarization.
    deriv=(flux(v+euler)-flux(v-euler))/2-flux(euler)
    ordinary=flux(v)
    # Enumerate displacements. Raw DFT normalizations give sum rather than mean over z.
    gradK=ifft(1j*k*m)
    hessK=ifft(-k[None]*k[:,None]*m)
    J,D=0.,0.
    # On this grid no wrap can alias a target of degree <= four in the original v
    # into the zero mode in x. In the z sum, surviving terms have frequency <= 6.
    for shift in np.ndindex((N,N,N)):
        dv=np.roll(v,tuple(-s for s in shift),axis=axes)-v
        db=np.roll(material,tuple(-s for s in shift),axis=axes)-material
        g=gradK[(slice(None),)+shift]
        h=hessK[(slice(None),slice(None))+shift]
        dv2=(dv*dv).sum(axis=0)
        J-=np.mean(np.einsum('i,i...->...',g,dv)*dv2)/4
        D-=np.mean((np.einsum('ij,i...,j...->...',h,dv,dv)+
                    np.einsum('i,i...->...',g,db))*dv2+
                   2*np.einsum('i,i...->...',g,dv)*(dv*db).sum(axis=0))/4
    print("3D direct and increment flux",ordinary,J)
    print("3D direct and material derivative",deriv,D)
    assert abs(ordinary-J)<2e-10 and abs(deriv-D)<2e-10
    assert abs(ordinary)>1e-6 and abs(deriv)>1e-6


if __name__=="__main__":
    cell()
    grid()
    print("Numerical controls passed.")
