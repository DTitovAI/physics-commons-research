"""Floating-point tests. Requires NumPy. No proof uses floating point.
The shear check integrates signed flux directly on a one-dimensional grid.
The three-dimensional integrator adapts the same author’s #642 control.
The packet check is a finite periodic approximation of the localization limit.
"""
import numpy as np
if not __debug__: raise SystemExit('Assertions required')

def shear(a,delta,sign,nu,n,steps):
    z=2*np.pi*np.arange(n)/n
    c=np.cos(z)
    k=np.fft.fftfreq(n)*n
    f=np.full(n,np.sqrt(3-a),complex)+2j*sign*delta*c
    def rhs(t,v):
        b=-1j*np.sqrt(a)*np.exp(-nu*t)*c*v
        return b-nu*np.fft.ifft(k**2*np.fft.fft(v)),-.5*np.exp(-2*nu*t)*(v.mean().conjugate()*b.mean()).real
    flux=0.
    h=.25/steps
    for i in range(steps):
        t=i*h
        x,ax=rhs(t,f)
        y,ay=rhs(t+h/2,f+x*h/2)
        v,av=rhs(t+h/2,f+y*h/2)
        w,aw=rhs(t+h,f+v*h)
        f+=(x+2*y+2*v+w)*h/6
        flux+=h*(ax+2*ay+2*av+aw)/6
    return flux

def pair(n,steps):
    a=.633966
    delta=.01
    def gap(x,y,s):
        return (shear(x,delta,s,1e-6,n,steps)-shear(y,delta,-s,1e-6,n,steps))/2
    p=gap(a,3-a,-1)
    q=gap(a,3-a,1)
    sym=gap(1.5,1.5,-1)
    base=gap(a,3-a,0)
    assert p>base+.147*delta and (p+q)/2>base+.012*delta**2 and sym>.18*delta
    return np.array([base,p,(p+q)/2,sym])

def packet(periods,n):
    # chi=exp(1-1/(1-r^2)) on its ball. curl(chi A) is evaluated analytically.
    R=periods*np.pi/2
    s=(np.arange(n)-n//2)*(4*R/n)
    x,y,z=s[:,None,None],s[None,:,None],s[None,None,:]
    t=1-(x*x+y*y+z*z)/R**2
    safe=np.maximum(t,1.e-12)
    chi=np.exp(1-1/safe)
    g=-2*chi/(R**2*safe**2)
    Ay=-np.sin(z)
    Az=-np.sin(x)-2*np.cos(x)*np.cos(z)
    w=[chi*np.cos(z)+g*(y*Az-z*Ay),
       chi*(np.cos(x)-2*np.sin(x)*np.cos(z))-g*x*Az,
       g*x*Ay]
    k=np.fft.fftfreq(n)*n/periods
    kr=np.fft.rfftfreq(n)*n/periods
    v=(k[:,None,None],k[None,:,None],kr[None,None,:])
    r=sum(ki*ki for ki in v)-1
    weight=np.exp(-r*r)*np.sinc(r)**2
    den=np.sum(chi**3)
    tot=0.
    for ui in w:
        fu=weight*np.fft.rfftn(ui,axes=(0,1,2))
        for kj,uj in zip(v,w):
            grad=np.fft.irfftn(1j*kj*fu,s=(n,n,n),axes=(0,1,2))
            tot+=np.sum(ui*uj*grad)
    return tot/den

def forecast(n,steps,nu):
    t = 1/512
    h = t/steps
    axes = (0,1,2)
    grid = np.arange(n)*(2*np.pi/n)
    x,y,z = np.meshgrid(grid,grid,grid,indexing="ij")
    phase = np.stack([np.sin(z+.17),np.sin(x+.51),np.sin(y+.77)],axis=-1)
    k = np.stack(np.meshgrid(*([np.rint(np.fft.fftfreq(n)*n)]*3),indexing="ij"),axis=-1)
    k2 = np.sum(k*k,axis=-1,keepdims=True)
    safe = (np.max(abs(k),axis=-1,keepdims=True)*3<n) & (k2>0)
    shell = k2[...,0]==1
    def freq(u):
        return np.fft.fftn(u,axes=axes,norm="forward")
    def phys(b):
        return np.fft.ifftn(b,axes=axes,norm="forward").real
    def rhs(b):
        omega = phys(1j*np.cross(k,b))
        m = freq(np.cross(phys(b),omega))
        m = safe*(m-k*np.sum(m*k,axis=-1,keepdims=True)/np.maximum(k2,1))
        return m-nu*k2*b, -np.vdot(b[shell],m[shell]).real

    # Isolated periodic representatives of the two pairs in Theorem F.
    # Return losses on the unit shell and integrated outward flux, normalized by E0.
    def simulate(u):
        b = safe*freq(u)
        energy = np.vdot(b,b).real/2
        initial = np.vdot(b[shell],b[shell]).real/2
        total = 0.
        for step in range(steps):
            a,e = rhs(b)
            c,g = rhs(b+h*a/2)
            d,j = rhs(b+h*c/2)
            f,l = rhs(b+h*d)
            b = b+h*(a+2*c+2*d+f)/6
            total += h*(e+2*g+2*j+l)/6
        return np.array([initial-np.vdot(b[shell],b[shell]).real/2,total])/energy
    def sign(sig):
        return simulate(np.stack([np.cos(z),np.cos(x)-2*sig*np.sin(x)*np.cos(z),0*y],axis=-1)/4)
    second = (sign(-1)-sign(1))/(2*t)
    third = (simulate(phase/np.sqrt(6))-simulate(phase*np.sqrt([.5,0,0])))/(2*t*t)
    assert np.min(second)>.12 and np.min(third)>.04
    return np.concatenate([second,third])


def forecast_test():
    print("Unit shell: two half gaps / t, three half gaps / t^2 (energy and integral in each pair)")
    for nu in (1e-6,1.):
        a=forecast(12,4,nu)
        b=forecast(16,8,nu)
        for n,m,z in ((12,4,a),(16,8,b)):
            print('mesh',n,'steps',m,'nu',nu,*(f'{x:.9f}' for x in z),flush=True)
        assert np.max(abs(a-b))<1.e-8

if __name__=='__main__':
    forecast_test()
    print('Transfer half gaps: baseline, aligned, centered, same velocity distribution')
    a,b=pair(24,32),pair(48,64)
    for x in (a,b):print(*(f'{j:.12f}' for j in x))
    assert np.max(np.abs(a-b))<1.e-11
    print('Cubic weighted input of localized packet divided by integral of chi^3. Periodic limit 0.5.')
    vals=[]
    for m,n in ((4,56),(8,88),(8,112),(12,132)):
        z=packet(m,n)
        print('Box periods',m,'mesh',n,'value',f'{z:.8f}',flush=True)
        vals.append(z)
    assert abs(vals[1]-vals[2])<.005 and abs(vals[-1]-.5)<abs(vals[0]-.5) and min(vals)>0
    print('Floating-point cross-checks passed.')
