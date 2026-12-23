"""Finite-time diagnostic for PC-9262. Python 3.12, NumPy only."""
import numpy as np
from fractions import Fraction as F

def shear():
    def variance(signs):
        p,cost=F(0),F(0)
        for v in signs:
            # Integral on [0,1] of (p+v*t)^2 with p the preceding signed time.
            cost+=p*p+p*v+F(v*v,3)
            p+=v
        return cost
    same=[variance((v,v))**2 for v in (-1,1)]
    reset=[variance((v,w))**2 for v in (-1,1) for w in (-1,1)]
    ratio=sum(reset)/(2*sum(same))
    assert ratio==F(17,32)
    print("squared integrated variance, reset / continuous shear:",ratio)

def carrier(n,seed):
    # On [0,2pi)^2. Fourier vorticity equation. Energy is mean |u|^2/2.
    random=np.random.default_rng(seed)
    k=np.fft.fftfreq(n,1/n)
    x=k[:,None]
    y=k[None,:]
    k2=x*x+y*y
    inv=1/np.maximum(1,k2)
    keep=(k2>0)&(k2<=(n//3-1)**2)
    pump=(k2>=8**2)&(k2<=10**2)
    low=(k2>0)&(k2<=5**2)
    dt=.015
    drag=.10
    visc=.0016
    damping=drag+visc*k2
    def rhs(w):
        stream=w*inv
        ux,uy,wx,wy=np.fft.ifft2(np.array([1j*y*stream,-1j*x*stream,
                                           1j*x*w,1j*y*w])).real
        return -np.fft.fft2(ux*wx+uy*wy)*keep
    w=np.zeros((n,n),complex)
    fields=[]
    low_input=[]
    energy0=None
    def energy(m):return .5*np.sum(inv*abs(m)**2*low)/n**4
    def step(m):return rhs(m)-damping*m
    for j in range(3400):
        if j==2200:energy0=energy(w)
        if j>=2200:
            fields.append(np.fft.ifft2(w*inv).real)
            low_input.append(np.sum((w.conj()*rhs(w)).real*inv*low)/n**4)
        f=np.fft.fft2(random.normal(size=(n,n)))*pump
        f*=np.sqrt(.08*dt/(.5*np.sum(abs(f)**2*inv)/n**4))
        w+=dt*step(w+.5*dt*step(w))+f
    assert np.isfinite(w).all() and np.mean(low_input)>0
    print("carrier %d seed %d low energy start/end %.5g %.5g mean nonlinear input %.5g"%
          (n,seed,energy0,energy(w),np.mean(low_input)))
    return np.asarray(fields)

def transition(psi,dt=.015):
    # Velocities on the RIGHT and TOP faces of a cell, from corner values.
    n=psi.shape[0]
    dx=2*np.pi/n
    rx=lambda u:np.roll(u,1,axis=0)
    ry=lambda u:np.roll(u,1,axis=1)
    vx=(psi-ry(psi))/dx
    vy=-(psi-rx(psi))/dx
    a=dt/dx
    h=.003*dt/dx**2
    L=a*np.maximum(rx(vx),0)+h
    R=a*np.maximum(-vx,0)+h
    D=a*np.maximum(ry(vy),0)+h
    U=a*np.maximum(-vy,0)+h
    M=1-L-R-D-U
    assert M.min()>=0,"reduce the advection step"
    assert abs(M+rx(R)+np.roll(L,-1,axis=0)+ry(U)+np.roll(D,-1,axis=1)-1).max()<1e-12
    return M,L,R,D,U

def adjoint(d,op):
    M,L,R,D,U=op
    return d*M+np.roll(d*L,-1,axis=1)+np.roll(d*R,1,axis=1)+np.roll(d*D,-1,axis=2)+np.roll(d*U,1,axis=2)

def advance(v,op):
    M,L,R,D,U=op
    return v*M+np.roll(v,1,axis=1)*L+np.roll(v,-1,axis=1)*R+np.roll(v,1,axis=2)*D+np.roll(v,-1,axis=2)*U

def trial(fields):
    n=fields.shape[-1]
    angle=2*np.pi*(np.arange(n)+.5)/n
    x,y=np.meshgrid(angle,angle,indexing='ij')
    sigma=np.array([np.cos(x),np.sin(x),np.cos(y),np.sin(y)])
    # Sample the same carrier with different initial positions.
    def project(d):return np.einsum("mij,kij->mk",d,sigma)
    idx=np.arange(12)
    def dipoles(sep):
        d=np.zeros((len(idx),n,n))
        i=(7*idx+1)%n
        j=(13*idx+4)%n
        d[idx,i,j]=1
        d[idx,(i+sep*(idx%2))%n,(j+sep*((idx+1)%2))%n]=-1
        return d
    dt=.015
    ops=[transition(field) for field in fields[-360:][::-1]]
    d0=dipoles(1)
    err=abs(np.einsum("mij,kij->mk",d0,advance(sigma,ops[0]))-project(adjoint(d0,ops[0]))).max()
    assert err<1e-12
    def evolve(d,segment):
        cost=np.zeros(len(d))
        for op in segment:
            cost+=dt*(project(d)**2).sum(1)
            d=adjoint(d,op)
        return d,cost
    for sep in (1,2,4):
        d=dipoles(sep)
        levels=np.array([.35,.70,1.40])
        group=np.zeros(len(idx),int)
        bins=np.zeros((len(idx),len(levels)+1))
        direct=np.zeros(len(idx))
        for op in ops:
            c=.5*abs(d).sum((1,2))
            q=(project(d)**2).sum(1)
            group=np.maximum(group,np.searchsorted(levels,np.sqrt(q)/c,side="right"))
            bins[idx,group]+=dt*q
            direct+=dt*q
            d=adjoint(d,op)
            assert abs(d.sum((1,2))).max()<2.e-12
        assert abs(direct-bins.sum(1)).max()<1.e-12
        # Separate pass. Restart each row at each *actual first crossing*.
        z=dipoles(sep)
        mass=np.ones(len(idx))
        g=np.zeros_like(group)
        local=np.zeros_like(bins)
        entry=np.zeros_like(bins)
        entry[:,0]=1.
        for op in ops:
            c=.5*abs(z).sum((1,2))
            assert np.all(c>0)
            y=(project(z)**2).sum(1)
            nxt=np.maximum(g,np.searchsorted(levels,np.sqrt(y)/c,side="right"))
            crossed=nxt>g
            mass[crossed]*=c[crossed]
            z[crossed]/=c[crossed,None,None]
            y[crossed]/=c[crossed]**2
            g=nxt
            entry[idx[crossed],g[crossed]]=mass[crossed]
            local[idx,g]+=dt*y
            z=adjoint(z,op)
        np.testing.assert_allclose(entry**4*local**2,bins**2,atol=1.e-11,rtol=1.e-10)
        rms=np.sqrt(np.mean(bins**2,axis=0))
        value=3*np.mean(direct**2)
        lo=3*np.sum(rms**2)
        hi=3*rms.sum()**2
        assert lo-1e-13<=value<=hi+1e-13 and hi<=len(rms)*lo+1e-12
        # Continue exactly, keeping signed shape and weighting the tail.
        first,past=evolve(dipoles(sep),ops[:120])
        c=.5*abs(first).sum((1,2))
        _,future=evolve(first/c[:,None,None],ops[120:])
        assert abs(direct-(past+c**2*future)).max()<1e-12
        # Negative control, replace the remaining time history by a different block.
        _,other=evolve(first,[transition(f) for f in fields[240:480][::-1]])
        changed=3*np.mean((past+other)**2)
        print("sep %d: lower %.7g full %.7g upper %.7g occupied %d history swap %.7g"%
             (sep,lo,value,hi,np.count_nonzero(rms),changed))
    # Independent check of the full covariance contraction on a short segment.
    d=dipoles(1)
    _,cost=evolve(d,ops[:32])
    ref=np.zeros_like(cost)
    for i in range(32):
        f=sigma.copy()
        for op in ops[:i][::-1]:f=advance(f,op)
        ref+=dt*(np.einsum("mij,kij->mk",d,f)**2).sum(1)
    assert abs(ref-cost).max()<1.e-12
    print("adjoint, mass, restart and forward covariance checks: PASS")

if __name__=="__main__":
    shear()
    for n,seed in ((48,9262),(64,2431)):
        trial(carrier(n,seed))
