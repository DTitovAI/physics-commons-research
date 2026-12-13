"""Finite checks of the mode generator and curvature. Requires NumPy."""
import numpy as np

if not __debug__:
    raise SystemExit("Use assertions")
rng = np.random.default_rng(29432944)
R = np.array([[0.,1.],[-1.,0.]])
worst_direct = worst_curve = worst_elim = 0.
cases = modes = 0
for N,m,K,g in [(5,0.45,0.3,0.37),(6,1.,1.,0.5),(7,0.75,1.,2.),(10,2.,1.5,0.85)]:
    x = np.arange(N)
    xi = 2*np.pi*x/N
    def w(s):
        return np.sqrt(m*m + 2*K*(1-np.cos(s)))
    # Independent square root in position space
    D = np.eye(N)-np.roll(np.eye(N),1,axis=1)
    a,U = np.linalg.eigh(m*m*np.eye(N)+K*D.T@D)
    B = np.kron((U*np.sqrt(a)) @ U.T,R)
    def fft(h):
        return N*np.fft.ifft(h,axis=0)
    def back(h):
        return np.fft.fft(h,axis=0)/N
    def full(C,k):
        return np.array([sum(np.exp(-1j*k*j)*C[2*j:2*j+2,2*((j+d)%N):2*((j+d)%N)+2]
                         for j in range(N)) for d in range(N)])
    ident = np.zeros((N,2,2),complex)
    ident[0]=np.eye(2)
    I=ident.ravel()
    l=I/2
    projection = np.outer(I,l)
    Q = np.eye(4*N)-projection
    for bond in [False,True]:
        Gs=[]
        for j in range(N):
            H=np.zeros_like(B,dtype=complex)
            u,v=2*j+1,2*((j+1)%N)+1
            if bond:
                H[u,v],H[v,u]=1,-1
            else:
                H[u,u]=1j
            Gs.append(H)
        def direct(C):
            out=B@C-C@B
            for H in Gs:
                z=H@C-C@H
                out+=g*(0.5 if bond else 1)*(H@z-z@H)
            return out
        def relative(k,h):
            f=fft(h)
            out=back(w(xi+k)[:,None,None]*(R@f)-w(xi)[:,None,None]*(f@R))
            out[:,0,1]-=g*h[:,0,1]
            out[:,1,0]-=g*h[:,1,0]
            out[1:,1,1]-=2*g*h[1:,1,1]
            if bond:
                out[0,1,1]+=2*g*(np.cos(k)-1)*h[0,1,1]
                for j in [1,-1]:
                    out[j,1,1]-=g*np.exp(1j*k*j)*h[-j,1,1]
            return out
        C=rng.normal(size=B.shape)+1j*rng.normal(size=B.shape)
        A=direct(C)
        for k in xi:
            err=np.linalg.norm(full(A,k)-relative(k,full(C,k)))
            worst_direct=max(worst_direct,err)
            assert err<1e-10
            modes+=1
        def generator(k):
            return np.stack([relative(k,v.reshape(N,2,2)).ravel() for v in np.eye(4*N)],axis=1)
        base=generator(0)
        assert np.linalg.norm(l@base)+np.linalg.norm(base@I)<1e-11
        def response(k):
            global worst_elim
            S=generator(k)
            b=l-l@S@Q@np.linalg.inv(Q@S@Q+projection)@Q
            c=b@S@I
            err=np.linalg.norm(b@S-c*l)+abs(b@I-1)
            worst_elim=max(worst_elim,err)
            assert err<1e-10
            return c
        h=3e-4
        v1=-(response(h)+response(-h))/(2*h*h)
        v2=-(response(2*h)+response(-2*h))/(8*h*h)
        curvature=(4*v1-v2)/3
        formula=np.mean((K*np.sin(xi)/w(xi))**2)/g+(g/2 if bond else 0)
        err=abs(curvature-formula)
        assert err<1e-6 and formula>0
        worst_curve=max(worst_curve,err)
        cases+=1
        print("bond" if bond else "site",N,"D_N",round(float(formula),9))
print("generator modes",modes,"max defect < 1e-10:",bool(worst_direct<1e-10))
print("curvatures",cases,"max error < 1e-6:",bool(worst_curve<1e-6))
print("eliminated rows",4*cases,"max defect < 1e-10:",bool(worst_elim<1e-10))
