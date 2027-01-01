"""Finite checks for PC-91701, Python 3.9+ with NumPy. No random sampling."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
import numpy as np

def spin_check(t):
    # Doubled weights, D_t. The full spinor is the sum of both half-spinors.
    # Tensoring by each minuscule representation keeps dominant sums.
    signs = list(product((-1,1), repeat=t))
    mult = Counter({(0,)*t: 1})
    for _ in range(t):
        nxt = Counter()
        for a,c in mult.items():
            for b in signs:
                w = tuple(x+y for x,y in zip(a,b))
                if all(w[i] >= w[i+1] for i in range(t-2)) and w[-2] >= abs(w[-1]):
                    nxt[w] += c
        mult = nxt
    shift = [2*(t-j-1) for j in range(t)]
    dim = cas = size = 0
    for w,c in mult.items():
        l = [x+y for x,y in zip(w, shift)]
        d = prod(F(l[i]**2-l[j]**2, shift[i]**2-shift[j]**2)
                 for i,j in combinations(range(t),2))
        assert d.denominator == 1 and d > 0
        v = c*d.numerator
        dim += v
        cas += v*sum(x*(x+2*y) for x,y in zip(w,shift))
        size += v*sum(x*x for x in w)
    assert dim == 2**(t*t) and cas == dim*t*t*(2*t-1)
    a = F(size, dim*t*(2*t-1))
    assert F(t,5) <= a <= t
    if t == 2:
        assert a == F(5,6)
    print("t =",t, "distinct weights =",len(mult),"a_t =",a)

# Exact tests of scalar constants. No rounding at margins.
assert F(16,30) < F(4,5)**2
assert 1/(2*(1-F(1,25))) < F(53,100)
assert 3/(1-F(1,25)) < 4
assert (1-F(1,75))**2 > F(9,10)
assert F(3,4)*F(1,5)*F(9,40) > F(18,100)**2
assert F(53,100)/25 < F(15,100)**2
assert F(3,100)**2/5 > F(1,10000)
assert 128*F(16,10**6) < F(1,3)
assert F(16,1000)+F(16,10**6) < F(2,100)
assert (1-F(98,3600))**128 < F(1,3)
assert 256*(10**7*F(3,2)+1)*3 < 12*10**9
for m in range(2,257):
    for t in range(1,m+1):
        assert m*t <= (m//t)*t*(2*t-1) <= 2*m*t
print("Scalar margins and 32895 dimension pairs OK")
for t in range(2,8):
    spin_check(t)

def kron(*ops):
    z = np.array([[1.0+0j]])
    for a in ops:
        z = np.kron(z,a)
    return z

I = np.eye(2)
X = np.array([[0.,1.],[1.,0.]])
Y = np.array([[0.,-1j],[1j,0.]])
Z = np.diag([1.,-1.])

def bilinears(m):
    c = [kron(*([Z]*j+[u]+[I]*(m-1-j))) for j in range(m) for u in (X,Y)]
    return {k:1j*c[k[0]]@c[k[1]] for k in combinations(range(2*m),2)}

def group():
    # t=2. Chiral two-dimensional subspaces. Use the six spin axes
    # in each of the two SU(2) factors of Spin(4).
    axes = [np.linalg.eigh(a)[1][:,j] for a in (X,Y,Z) for j in (0,1)]
    bases = [np.eye(4)[:,idx] for idx in ([0,3],[1,2])]
    effects = []
    def projector(u):
        return np.outer(u,u.conj())
    for c in bases:
        u,v = c.T
        effects.append(projector((np.kron(u,v)-np.kron(v,u))/np.sqrt(2)))
        for a in axes:
            effects.append(projector(np.kron(c@a,c@a))/2)
    c,d = bases
    for a,b in product(axes, repeat=2):
        effects.append((projector(np.kron(c@a,d@b))+projector(np.kron(d@b,c@a)))/9)
    E = np.array(effects)
    assert np.allclose(E.sum(0),np.eye(16),atol=1e-12,rtol=0)
    G = np.array([kron(b,np.eye(4))+kron(np.eye(4),b) for b in bilinears(2).values()])
    tr = E.trace(axis1=1,axis2=2).real
    v = np.einsum('ijk,akj->ia',E,G).real/tr[:,None]
    assert np.max(np.abs(v.T@tr)) < 1e-12
    assert np.max(np.abs(v.T@(v*tr[:,None])/16-np.eye(6)*5/6)) < 1e-12
    return E,v

def direct():
    # Two groups in the same block. Global mode order 0,1 then 2,3.
    E,v = group()
    B = bilinears(4)
    keys = list(B)
    selected = [i for i,(j,l) in enumerate(keys) if j//4 == l//4]
    V = np.array([np.r_[a,b] for a in v for b in v])
    r = 0.1
    samples = [np.eye(28)[0],np.eye(28)[3],np.ones(28)]
    samples += [np.cos(j*np.arange(1.,29.)) for j in range(1,13)]
    dep = good = count = 0
    for direction in samples:
        H = sum(x*b for x,b in zip(r*direction/np.linalg.norm(direction),B.values()))
        s,U = np.linalg.eigh(H)
        rho = (U*(np.exp(s)/np.exp(s).sum())) @ U.conj().T
        gamma = np.array([np.trace(rho@b).real for b in B.values()])
        for survival in [1.,np.sqrt(0.75)]:
            state = survival*rho + (1-survival)*np.eye(16)/16
            # reorder A1 B1 A2 B2 to A1 A2 B1 B2, even group effects
            W = kron(state,state).reshape([4]*8).transpose(0,2,1,3,4,6,5,7)
            probs = np.einsum('aij,bkl,jlik->ab', E,E,W.reshape([16]*4),
                              optimize=True).real.flatten()
            assert probs.min() > -1e-12 and abs(probs.sum()-1) < 1e-12
            mu = probs@V
            cov = V.T@(V*probs[:,None])-np.outer(mu,mu)
            assert np.linalg.eigvalsh(cov)[-1] < 4
            dep += int(np.linalg.norm(cov[:6,6:]) > 1e-9)
            z = gamma[selected]
            assert np.linalg.norm(mu-survival*(5/6)*z) <= np.sqrt((5/6)*0.53)*2*r*r
            if z@z >= (12/56)*(gamma@gamma):
                assert mu@mu >= 8*r*r/(10000*4)
                good += 1
            count += 1
    assert 0 < dep <= count and 0 < good < count
    print("m=4, t=2:",count,"joint laws,",len(V),"outcomes each,",
          dep,"nonzero cross-covariances,",good,"good frames")
direct()
