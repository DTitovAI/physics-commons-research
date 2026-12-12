"""Numerical independent test, using the convective term and direct angular integration.
Requires NumPy. This does not test any high-Re scaling assumption.
"""
import numpy as np

if not __debug__: raise SystemExit("Enable assertions")
r = np.array([1.,1.62522147,2.56004138,3.])
def phi(x):
    return 15*((3-x*x)*np.sin(x)-3*x*np.cos(x))/x**5

def average_grid():
    z, w = np.polynomial.legendre.leggauss(40)
    p = np.arange(96)*np.pi/48
    x = np.sqrt(1-z[:,None]**2)*np.exp(1j*p)
    e = np.stack((x.real,x.imag,np.broadcast_to(z[:,None],x.shape)),2)
    return e.reshape(-1,3), np.repeat(w/192,96)
e, wt = average_grid()
weights = np.linalg.solve(phi(np.sqrt(np.arange(1,5)[:,None])*r),np.ones(4))

def test(ks,v,nu,equilibrium):
    k = np.vstack((ks,-ks))
    u = np.vstack((v,v.conj()))
    assert np.max(np.abs(np.sum(k*u,1))) < 1e-13
    n = np.sum(k*k,1)
    V = np.sum(abs(u)**2,1)
    idx = {tuple(p):i for i,p in enumerate(k)}
    force = np.zeros_like(u)
    triples = []
    for i,p in enumerate(k):
        for j,q in enumerate(k):
            if tuple(p+q) not in idx: continue
            force[idx[tuple(p+q)]] -= 1j*np.dot(q,u[i])*u[j]
            triples.append((i,j,idx[tuple(-p-q)]))
    force -= (np.sum(k*force,1)/n)[:,None]*k
    N = np.sum(force*u.conj(),1).real
    D = nu*n*V
    I = np.where(n<=4,D-N,0.)
    dV = 2*(N+I-D)
    assert abs(N.sum())<1e-12 and np.linalg.norm(N)>1e-4
    if equilibrium:
        residual=force-nu*n[:,None]*u+(I/V)[:,None]*u
        assert abs(residual).max()<1e-12 and abs(dV).max()<1e-12
    else:
        assert abs(dV).max()>1e-4 and min(I)<0
    Y=[]
    G=[]
    for h in r:
        z=np.expm1(1j*h*(e @ k.T))
        ell=z*(e @ u.T)
        S=wt @ np.sum(abs(ell)**2,1)
        T=wt @ (abs(z)**2 @ V)
        B=wt @ sum(ell[:,i]*ell[:,j]*ell[:,l] for i,j,l in triples)
        y=-1.25*B.real/h+7.5*nu*(T-3*S)/h**2
        f=phi(h*np.sqrt(n))
        assert abs(B.imag)<1e-12
        assert abs(1.25*B.real/h - f @ N)<2e-11
        assert abs(7.5*nu*(T-3*S)/h**2 - f @ D)<2e-11
        assert abs(y-f @ (I-dV/2))<2e-11
        G.append(-1.25*B.real/h)
        Y.append(y)
    psi=phi(np.sqrt(n[:,None])*r) @ weights
    storage=(1-psi) @ dV/2
    recovered=weights @ Y-storage
    assert abs(recovered-D.sum())<5e-11
    assert abs(weights @ (np.array(Y)-np.array(G))-D @ psi)<5e-11
    if not equilibrium: assert abs(storage)>1e-4
    print('equilibrium' if equilibrium else 'instantaneous',len(triples),'ordered triples')
    print('direct %.9f, corrected %.9f, storage %.9f'%(D.sum(),recovered,storage))

# Exact equilibrium of a six-mode projected system with fixed low energies.
k=np.array([[1,0,0],[0,2,0],[1,2,0]])
u=np.array([[0,1,0],[1,0,0],[0,0,0]],complex)
nu0=0.15
b=-1j*(2*u[1]+u[0])
u[2]=(b-k[2]*np.dot(b,k[2])/5)/(5*nu0)
test(k,u,nu0,True)

# An anisotropic snapshot involving all four forced shells and several high modes.
k=np.array([[1,0,0],[0,2,0],[1,2,0],[1,1,0],[1,1,1],[0,0,1],
            [2,2,1],[2,2,0],[1,2,1],[1,-1,1],[1,0,2]])
rng=np.random.default_rng(4615)
u=(rng.normal(size=k.shape)+1j*rng.normal(size=k.shape))*.24
u-=k*(np.sum(k*u,1)/np.sum(k*k,1))[:,None]
test(k,u,.001,False)
print("Direct checks passed")
