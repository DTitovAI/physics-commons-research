"""NumPy controls for the planar translation and a 3D energy identity.
No claim to simulate random first-passage times.
"""
import numpy as np

if not __debug__:
    raise SystemExit("Assertions are required")

def basis(n,dim,limit):
    k=np.array(np.meshgrid(*([np.fft.fftfreq(n,d=1/n)]*dim), indexing="ij"))
    k2=(k*k).sum(axis=0)
    keep=(np.max(np.abs(k),axis=0)<=limit)&(k2>0)
    assert n>3*limit
    def project(x):
        return (x-k*(k*x).sum(axis=0)/np.maximum(k2,1))*keep
    axes=tuple(range(-dim,0))
    f=lambda x:np.fft.fftn(x,axes=axes,norm="forward")
    g=lambda x:np.fft.ifftn(x,axes=axes,norm="forward").real
    def conv(x,y):
        # Explicitly contract u_j partial_j v_i in physical space.
        return project(f(sum(q*g(1j*kj*y) for q,kj in zip(g(x),k))))
    return k,k2,f,g,project,conv

def translation():
    n=64
    k,k2,f,g,project,B=basis(n,2,20)
    low=(k2>0)&(k2<=2)
    x,y=np.meshgrid(*([2*np.pi*np.arange(n)/n]*2),indexing="ij")
    def mode(i,j,phi=0.):
        return np.array([j,-i])[:,None,None]*np.sin(i*x+j*y+phi)
    def pulse(w,eps):
        # Integrate a scaled deterministic Navier-Stokes step, then undo the kick.
        h=1/4
        v=w.copy()
        sv=np.sqrt(eps)
        def drift(z):
            return -sv*B(z,z)-eps*0.02*k2*z
        for _ in range(4):
            a=drift(v)
            b=drift(v+h*a/2)
            c=drift(v+h*b/2)
            d=drift(v+h*c)
            v=v+h*(a+2*b+2*c+d)/6
        return (v-w)/sv
    equal=project(f(mode(8,0)+mode(0,8)))
    assert np.linalg.norm(B(equal,equal))<1e-10
    assert np.linalg.norm(pulse(equal,1e-6)*low)<1e-10
    mixed=project(f(mode(8,0)+mode(8,1)))
    target=-B(mixed,mixed)
    assert np.max(np.abs(g(target*low)[0]+4*np.sin(y)))<1e-10
    assert np.max(np.abs(g(target*low)[1]))<1e-10
    phases=[]
    for phase in [0.,np.pi/2]:
        u=project(f(mode(8,0)+mode(8,1,phase)))
        z=-B(u,u)[0,0,1]
        phases.append([z.real,z.imag])
    assert np.linalg.matrix_rank(np.array(phases),tol=1e-10)==2
    print("Equal shell gives no low response. Neighboring pair spans both low phases.")
    print("Low velocity limit in component 1: -4 sin(y)")
    previous=1e6
    for eps in [1e-6,1e-8,1e-10]:
        z=pulse(mixed,eps)
        error=np.linalg.norm(z-target)
        print("epsilon=%.0e  total error %.4g  low error %.4g"%
            (eps,error,np.linalg.norm((z-target)*low)))
        assert error<0.2*previous
        previous=error
    assert previous<1e-2

def three_d():
    n=16
    k,k2,f,g,project,B=basis(n,3,5)
    rng=np.random.default_rng(2719)
    for _ in range(8):
        u,v=[project(f(rng.standard_normal(k.shape))) for _ in range(2)]
        assert np.linalg.norm((k*u).sum(axis=0))<1e-11
        e=np.vdot(v,B(u,v)).real
        assert abs(e)<1e-11
        w=u-v
        # Energy production of the difference reduces to the reference strain.
        left=np.vdot(w,B(u,u)-B(v,v)).real
        right=np.vdot(w,B(w,v)).real
        assert abs(left-right)<1e-11
    print("Eight 3D dealiased checks passed for transport cancellation and relative energy.")

if __name__=="__main__":
    translation()
    three_d()
