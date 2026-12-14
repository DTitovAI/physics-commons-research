"""Continuum quadratures and an independent sampled-memory test. Python 3 + NumPy."""
import math
import numpy as np

if not __debug__:
    raise SystemExit("Enable assertions")
pi = np.pi
bands = [(-0.5, 0.5), (2., 3.5)]

def taper(e,l,r):
    return np.exp(1.-(r-l)**2/(4*(e-l)*(r-e)))

def jacobi(t,m):
    """Jacobi sn, cn and dn by descending arithmetic/geometric means."""
    a, b = np.ones_like(m), np.sqrt(1-m)
    ladder = []
    for _ in range(6):
        ladder.append((a-b)/(a+b))
        a,b = (a+b)/2,np.sqrt(a*b)
    assert np.max(np.abs(a-b)) < 5e-15
    phi = 64*a*t
    for c in reversed(ladder):
        phi = (phi+np.arcsin(c*np.sin(phi)))/2
    sn = np.sin(phi)
    return sn, np.cos(phi), np.sqrt(1-m*sn**2)

def ab(e,t,passing):
    # u(-t)=(u*A + sin(z)*B)/(1-C*sin(z/2)^2).
    mu = (e+1)/2
    if passing:
        m = 1/mu
        S,C,D = jacobi(np.sqrt(mu)*t,m)
        return D,S*C/np.sqrt(mu),m*S*S
    S,C,D = jacobi(t,mu)
    return C,S*D,S*S

def rk(z,u,t):
    # Independent backward characteristic in (z,u).
    n = int(2000*(1+t))
    ds = -t/n
    y = complex(z,u)
    def f(x):
        return complex(x.imag,-math.sin(x.real))
    for _ in range(n):
        a = f(y)
        b = f(y+ds*a/2)
        c = f(y+ds*b/2)
        d = f(y+ds*c)
        y += ds*(a+2*b+2*c+d)/6
    return y.imag

def checks():
    err = []
    for z,u in [(1.,1.),(0.4,-1.5),(1.,2.5),(-1.,-2.4)]:
        e = u*u/2-math.cos(z)
        for t in [0.33,6.7,18.7]:
            A,B,C = ab(np.array([e]),t,e>1)
            val = (u*A[0]+math.sin(z)*B[0])/(1-C[0]*math.sin(z/2)**2)
            err.append(abs(val-rk(z,u,t)))
    print("Jacobi vs independent RK4, 12 errors all < 2e-10",max(err)<2e-10)
    assert max(err)<2e-10
    # Check arcsine reduction of the charge integral.
    y = np.sin((np.arange(80)+0.5)*pi/160)**2
    for v in np.linspace(-1,1,17):
        for b in np.linspace(6,7,9):
            assert abs((10-b+2*(v+(b-v)*y)).mean()-(10+v))<1e-12
    print("Poisson density tested on 153 pairs")

def asymptotic(power=1,n=1024,angles=256):
    # Uniform orbit time corresponds to uniform Fourier angle.
    # The parallel signs have the same squared coefficients.
    assert power in (1,2) and angles%4==0
    ans = np.zeros((2,2))
    harmonics=np.abs(np.fft.fftfreq(angles)*angles)
    theta=np.arange(angles)[None,:]/angles
    z = (np.arange(192)+0.5)*pi/192
    for j,(l,r) in enumerate(bands):
        e = (l+(np.arange(n)+0.5)*(r-l)/n)[:,None]
        if j:
            U = np.sqrt(2*(e+np.cos(z)))
            T = 2*pi*(1/U).mean(axis=1)
            dT = -2*pi*(U**-3).mean(axis=1)
            E2 = 2*pi*U.mean(axis=1)/T
            var = E2-(2*pi/T)**2
        else:
            v = z/2
            m = (1+e)/2
            P = (1-m*np.sin(v)**2)**-0.5
            T = 2*pi*P.mean(axis=1)
            dT = 2*pi*(P**3*np.sin(v)**2/4).mean(axis=1)
            var = 2*pi*(4*m*np.cos(v)**2*P).mean(axis=1)/T
        omega = 2*pi/T
        dw = -omega*dT/T
        mu=(e+1)/2
        if j:
            velocity=2*np.sqrt(mu)*jacobi(np.sqrt(mu)*T[:,None]*theta,1/mu)[2]
        else:
            velocity=2*np.sqrt(mu)*jacobi(T[:,None]*theta,mu)[1]
        signal=velocity**power
        spectrum=np.abs(np.fft.fft(signal,axis=1)/angles)**2
        nonzero=spectrum[:,1:].sum(axis=1)
        if power==1:
            assert np.max(abs(nonzero-var))<1e-12
        else:
            assert np.max(abs(nonzero-signal.var(axis=1)))<1e-12
            if not j:
                assert spectrum[:,1::2].max()<1e-20
                assert spectrum[:,2].min()>1e-3
                assert spectrum[:,4].max()>1e-6
        weighted=(spectrum[:,1:]/harmonics[None,1:]).sum(axis=1)
        E = e.ravel()
        for potential in ([-1,1] if j else [-1]):
            u = np.sqrt(2*(E-potential))
            for index,mass in enumerate((weighted,nonzero)):
                V=(2/3)*(r-l)*taper(E,l,r)**2*mass/(2*pi*np.abs(dw)*u)
                ans[index]+=[V.mean(),(V*(omega/(u*dw))**2).mean()]
    return ans

def rates(t,nu,nz,ntab,power=1):
    # Exact characteristics with a=u^power*(2s-1), midpoint grids in u and z.
    # Use reflection in z, and symmetry to integrate u>0 and multiply by 2.
    z = (np.arange(nz)+0.5)*pi/nz
    co = np.cos(z)
    sin2 = np.sin(z)**2
    tables = []
    for j,(l,r) in enumerate(bands):
        e = np.linspace(l,r,ntab+1)
        if j:
            # Independently compute the signed orbit mean on the positive leg.
            v = np.zeros_like(e)
            for c in np.cos((np.arange(64)+0.5)*pi/64):
                v += (2*(e+c))**(-0.5)/64
            mean = 1/v
        else: mean = np.zeros_like(e)
        if power==2:
            # Independent time average of squared speed on each branch.
            p=(np.arange(96)+.5)*pi/96
            if j:
                speed=np.sqrt(2*(e[:,None]+np.cos(p)))
                mean=speed.mean(axis=1)/(1/speed).mean(axis=1)
            else:
                mu=(e[:,None]+1)/2
                dt=(1-mu*np.sin(p/2)**2)**(-.5)
                mean=(4*mu*np.cos(p/2)**2*dt).sum(axis=1)/dt.sum(axis=1)
        tables.append((*ab(e,t,j),mean))
    accum = np.zeros(4)
    for start in range(0,nu,64):
        u = ((np.arange(start,min(nu,start+64))+0.5)*3/nu)[:,None]
        E = u**2/2-co
        total = np.zeros_like(E)
        flux = np.zeros_like(E)
        stat = np.zeros_like(E)
        for j,(l,r) in enumerate(bands):
            i,k = np.nonzero((l<E)&(E<r))
            e = E[i,k]
            if e.size == 0: continue
            x = ntab*(e-l)/(r-l)
            ii = np.minimum(x.astype(int),ntab-1)
            # Cubic interpolation, using a one-sided stencil at the ends.
            q = np.clip(ii-1,0,ntab-3)
            w = x-q
            w0,w1,w2,w3 = (-(w-1)*(w-2)*(w-3)/6, w*(w-2)*(w-3)/2,
                               -w*(w-1)*(w-3)/2,w*(w-1)*(w-2)/6)
            A,B,C,m0 = [w0*arr[q]+w1*arr[q+1]+w2*arr[q+2]+w3*arr[q+3]
                         for arr in tables[j]]
            weight = taper(e,l,r)
            inv=1/(1-C*(1-co[k])/2)
            even=inv*u[i,0]*A
            odd_factor=inv*B
            if power==1:
                total[i,k]=weight*even
                flux[i,k]=-weight*sin2[k]*odd_factor
            else:
                total[i,k]=weight*(even**2+sin2[k]*odd_factor**2)
                flux[i,k]=-2*weight*even*sin2[k]*odd_factor
            stat[i,k] = weight*m0
        M,N,S = (a.mean(axis=1) for a in (total,flux,stat))
        accum += np.array([t*np.sum((M-S)**2),t**3*np.sum(N**2),
                           t*np.sum(M**2-S**2),np.sum(S**2)])
    # du=3/nu, factor 2 for both signs, integral (2s-1)^2 ds = 1/3.
    return (2/nu)*accum

def memory():
    # Finite angular rings in both bands. Unitary shifts, piecewise velocity
    # projection, conditional force output. This checks the algebra, not rates.
    m,N = 15,128
    e = np.array([-.3,.2,2.4,3.1,2.4,3.1])
    v = (e+1)[:,None]/2
    passing = v>1
    params = np.where(passing,1/v,v)
    mean,b = np.ones_like(params),np.sqrt(1-params)
    for _ in range(6): mean,b = (mean+b)/2,np.sqrt(mean*b)
    q = np.arange(N)[None,:]*np.where(passing,pi,2*pi)/(mean*N)
    sn,cn,dn = jacobi(q,params)
    sign = np.array([1.,1.,1.,1.,-1.,-1.])[:,None]
    u = 2*np.sqrt(v)*np.where(passing,sign*dn,cn)
    force = -2*sn*np.where(passing,sign*cn,np.sqrt(v)*dn)
    index = np.clip(((u+3)*m/6).astype(int),0,m-1)
    P = np.eye(m)[index.ravel()]
    P = P[:,P.sum(axis=0)>0]
    P = P/np.linalg.norm(P,axis=0)
    def step(X):
        return np.concatenate([np.roll(x,int(n),axis=0)
                      for x,n in zip(np.split(X,6),[7,6,13,15,13,15])])
    def obs(X):return P.T @ (force.ravel()[:,None]*X)
    Z = P.copy()
    truth = P.copy()
    K,J,C,D = [],[],[],[]
    for n in range(18):
        c,d = P.T @ truth,obs(truth)
        C.append(c)
        D.append(d)
        J.append(obs(Z))
        Z = step(Z)
        K.append(P.T @ Z)
        Z -= P @ K[-1]
        truth = step(truth)
        predict = sum(k @ z for k,z in zip(K,reversed(C)))
        f = sum(k @ z for k,z in zip(J,reversed(C)))
        assert np.max(np.abs(predict-P.T @ truth))<1e-11
        assert np.max(np.abs(f-d))<1e-11
        # Triangular recovery of the same operators from C,D.
        assert np.max(np.abs(K[-1]-(P.T @ truth-sum(k @ z for k,z in zip(K[:-1],reversed(C))))))<1e-11
        assert np.max(np.abs(J[-1]-(d-sum(k @ z for k,z in zip(J[:-1],reversed(C))))))<1e-11
    err = np.linalg.norm(C[-1]-np.linalg.matrix_power(C[1],17))
    print(f"Discrete history check, 18 levels, tolerance 1e-11, reset discrepancy {err:.5f}")
    assert err>0.01

if __name__ == "__main__":
    checks()
    memory()
    for power in (1,2):
        print(f"Test a = u^{power} (2s-1)")
        pred,old=asymptotic(power)
        assert np.max(abs(pred/asymptotic(power,512,128)[0]-1))<1.e-9
        print("Weighted predictions:",*(f"{x:.9f}" for x in pred))
        print("Unweighted comparison only:",*(f"{x:.9f}" for x in old))
        print("Omission bias, percent:",*(f"{x:.6f}" for x in (100*(old/pred-1))))
        if power==2:
            assert np.all(old/pred-1 > [.13,.21])
        print("t, Nu, Nz (half interval), t mean-error^2, t^3 flux^2, t quadratic excess, stationary signal^2")
        rows=[]
        grid=[(32,512,512),(128,768,768),(512,1536,1536),(1024,2048,2048),(1024,3072,3072)]
        if power==2: grid += [(1024,4096,4096),(1024,5120,5120)]
        for t,nu,nz in grid:
            A=rates(t,nu,nz,nu*32,power)
            rows.append(A)
            print(t,nu,nz,*(f"{x:.9f}" for x in A),flush=True)
        print("Final relative errors, percent:",*(f"{x:.6f}" for x in (100*abs(rows[-1][:2]/pred-1))))
        assert np.max(abs(rows[-1][:2]/pred-1))<.025
        assert abs(rows[-1][2]/pred[0]-1)<.025
        assert np.max(abs(rows[-1]/rows[-2]-1))<.003
        assert rows[-1][-1]>.01
        if power==2:
            assert np.all(abs(rows[-1][:2]/old-1)>.1)
    print("Numerical checks passed. No numerical tolerance is used in the proof.")
