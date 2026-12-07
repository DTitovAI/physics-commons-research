"""Independent finite spin checks, not a proof of the asymptotic limit.
Python 3.9+, NumPy. Use python3 -I check_small.py with assertions enabled.
"""
import itertools
from decimal import Decimal as D, getcontext
import numpy as np

getcontext().prec=60
tol = 2.e-9
def close(x,y):
    assert np.max(np.abs(np.asarray(x)-np.asarray(y))) < tol

# Direct real spin Hamiltonian in the X basis. Site zero is the low bit.
def spin_H(n, boundary):
    z = np.arange(2**n)
    H = np.zeros((len(z),len(z)))
    for j in range(n):
        H[z,z] -= (1.05 + .17*(boundary and j==0))*(1-2*((z>>j)&1))
        if j+1<n:
            H[z,z^(3<<j)] -= 1.
    return H

def properties(x):
    x = np.maximum(x,0.)
    x = x/x.sum()
    s = -sum(z*np.log(z) for z in x if z>1.e-15)
    return np.sort(x)[::-1],s

def gaussian(R):
    sv = np.linalg.svd(R,compute_uv=False)
    assert sv[0] < 1+tol
    x = np.array([1.])
    for z in sv:
        x = np.kron(x,[(1+z)/2,(1-z)/2])
    return properties(x)

def refined_modes(n,sv):
    # Rare outcome branches magnify double precision errors. Refine the
    # Jacobi eigenpairs of M^T M by a three-term recurrence in Decimal.
    h=[D('1.22')]+[D('1.05')]*(n-1)
    diag=[x*x+int(i<n-1) for i,x in enumerate(h)]
    def boundary(lam):
        v,d=[D(1)],[D(0)]
        for j in range(n):
            off=h[j+1] if j+1<n else D(1)
            a=(diag[j]-lam)*v[j]
            b=(diag[j]-lam)*d[j]-v[j]
            if j:
                a-=h[j]*v[j-1]
                b-=h[j]*d[j-1]
            v.append(a/off)
            d.append(b/off)
        return v[:-1],v[-1],d[-1]
    us,vs=[],[]
    for sig in sv:
        lam=D(str(float(sig)))**2
        for _ in range(5):
            v,err,der=boundary(lam)
            lam-=err/der
        v,err,der=boundary(lam)
        assert abs(err)<D('1e-48')
        scale=sum(x*x for x in v).sqrt()
        v=[x/scale for x in v]
        u=[(h[j]*v[j]-(v[j-1] if j else 0))/lam.sqrt() for j in range(n)]
        us.append(u)
        vs.append(v)
    return np.array(us).T,np.array(vs)

def sites(n):
    m=n//4
    energies,states = np.linalg.eigh(spin_H(n,True))
    target = np.linalg.eigvalsh(spin_H(m,False))
    assert np.diff(energies).min() > tol
    M = 1.05*np.eye(n)-np.eye(n,k=-1)
    M[0,0] += .17
    U,s,Vh=np.linalg.svd(M)
    Ud,Vhd=refined_modes(n,s)
    signs=np.array(list(itertools.product([-1,1],repeat=n)))
    order=np.argsort(-signs@s)
    close(-signs[order]@s,energies)
    data=np.zeros((n-m+1,3))
    count=0
    for ix,sgn in enumerate(signs[order]):
        Rd = (Ud*sgn.tolist())@Vhd
        R = Rd.astype(float)
        close(R,(U*sgn)@Vh)
        base,s0 = gaussian(R[-m:,-m:])
        psi = states[:,ix]
        for ell in range(n-m+1):
            # Compare spin partial traces with sequential fermion conditioning.
            X = psi.reshape(2**m,-1,2**ell)
            sm=mass=passive=fluct=0.
            mean=np.zeros((m,m))
            for y in range(2**ell):
                L=X[:,:,y]
                rho=L@L.T
                p=np.trace(rho)
                T=Rd.copy()
                q=D(1)
                for i in range(ell):
                    v=1-2*((y>>i)&1)
                    z=1+v*T[0,0]
                    q*=z/2
                    assert q>0
                    T=T[1:,1:] - v*np.outer(T[1:,0],T[0,1:])/z
                close(p,float(q))
                assert p>0
                r=T[-m:,-m:].astype(float)
                spectrum,ent=properties(np.linalg.eigvalsh(rho/p))
                close(gaussian(r)[0],spectrum)
                mass+=p
                sm+=p*ent
                passive+=p*(spectrum@target)
                fluct+=p*np.sum((r-R[-m:,-m:])**2)
                mean+=p*r
                count+=1
            close(mass,1.)
            close(mean,R[-m:,-m:])
            b=np.sum(R[:ell,-m:]**2,axis=1)
            c=np.sum(R[-m:,:ell]**2,axis=0)
            gain=(base@target-passive)/m
            assert gain>=-tol
            assert s0-sm+tol >= fluct/2
            assert fluct/2+tol >= b@c/4
            data[ell]+=[gain,(s0-sm)/m,(b@c)/(4*m)]
    data/=2**n
    close(data[0],0)
    assert (np.diff(data[:,0])>=-tol).all()
    print('N =',n,'states =',len(states),'weighted branches checked =',count)
    print('measured sites, mean work gain per spin, entropy drop per spin, entropy lower bound')
    for j,row in enumerate(data):print(j,*(format(x+0.,'.8f') for x in row))
if __name__=='__main__':
    sites(4)
    sites(8)
    print('PASS. Finite checks only. The limiting assertion is analytical.')
