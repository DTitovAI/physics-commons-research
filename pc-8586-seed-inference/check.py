"""Deterministic diagnostics for PC-8586. Python 3 and NumPy only."""
import math as m
import numpy as np
from numpy.polynomial import legendre as leg
from numpy.polynomial import Polynomial as Poly

def joint_test():
    # All weights are per merging binary, before selection.
    d = 300.
    t = [45*m.log(50000/x) for x in (100, 10000)]
    assert 0 < t[1] < 100 < t[0] < d
    print("Minimum growth times (Myr)", *(round(v,4) for v in t))
    # Catalog bins 1,2. Columns L,L and H,H. Other outcome = undetected.
    K = np.array([[.36, .12],[.04,.68]])
    def cat(w):
        q = K @ np.array([1-w,w])
        return q/q.sum()
    truth = .3
    p = cat(truth)
    v = np.linalg.solve(K,p)
    assert abs(v[1]/v.sum()-truth)<1e-14
    print("Observed bin 2, detected heavy share, intrinsic share",round(p[1],6),
          round(.8*truth/(.4+.4*truth),6),round(v[1]/v.sum(),6))
    # Affinity optimum on disjoint Bernoulli intervals is at adjacent ends.
    lo, hi = cat(.2), cat(.5)
    test = np.sqrt(hi/lo)
    rho = lo @ test
    for a in np.linspace(0,1,201):
        if a<=.2: assert cat(a) @ test <= rho+1e-13
        if a>=.5: assert cat(a) @ (1/test) <= rho+1e-13
    print("Affinity, upper bound at n=50, sufficient n for .05",
          round(rho,8),round(rho**50,7),m.ceil(m.log(.05)/m.log(rho)))

def kernel(y,x):
    return np.exp(-.5*(y[:,None]-x[None,:])**2)/np.sqrt(2*np.pi)

def quad(left,right,n=144):
    y,w = leg.leggauss(n)
    return left+(y+1)*(right-left)/2, w*(right-left)/2

def adversary():
    # Discrete mirrored quadrature. Measured divergence by two integrations.
    a,B = .5,1.5
    for ell in (2,4,6):
        angle = (np.arange(384)+.5)*np.pi/384
        t = (B*B+a*a+(B*B-a*a)*np.cos(angle))/2
        x = np.r_[np.sqrt(t),-np.sqrt(t)]
        v = np.exp(.5*t)*np.cos(ell*angle)/np.sqrt(t)
        h = np.r_[v,-v]
        pp,pm = np.maximum(h,0), np.maximum(-h,0)
        pp /= pp.sum()
        pm /= pm.sum()
        w = (pp-pm)*np.exp(-x*x/2)
        assert max(abs(w @ ((x/B)**j)) for j in range(2*ell+1)) < 2e-13
        diff = abs((pp-pm)[x>0].sum())
        assert diff>1e-5
        def chisq(bounds,n):
            y,dy = quad(*bounds,n)
            f = kernel(y,x)
            p,q = f @ pp,f @ pm
            p /= p @ dy
            q /= q @ dy
            return ((p-q)**2/q) @ dy
        values=[]
        for bounds in [(-.8,1.2),(-.8,12.),(-12.,12.)]:
            e = chisq(bounds,150)
            assert abs(e-chisq(bounds,216)) < 1e-5*e+1e-28
            values.append(e)
        print("k=%2d share contrast %.6f chi2 [window, threshold*, all*]" %
              (2*ell,diff),*("%.4g"%v for v in values))
    print("* Integrals truncated at +/-12. Finite quadrature examples only.")

def inverse():
    # Directly test the derivative functional and tilted weighting for small k.
    a,b = -.8,1.2
    y,w = quad(a,b)
    k = 3
    mdeg = 2*k
    coeff = np.array([.5,.75,.25,-.1])
    Q = Poly([0.])
    for i in range(mdeg+1):
        P = leg.Legendre.basis(i,domain=[a,b]).convert(kind=Poly)
        moment = sum(m.factorial(j)*t*coeff[j] for j,t in enumerate(P.coef[:k+1]))
        Q = Q+P*moment*((2*i+1)/(b-a))
    errors=[]
    for j in range(mdeg+1):
        target = m.factorial(j)*coeff[j] if j<=k else 0.
        errors.append(abs((Q(y)*y**j) @ w-target))
    assert max(errors)<2e-9
    x = np.array([-.6,.7])
    f = kernel(y,x) @ np.array([.2,.8])
    Z = f @ w
    observed = (w*Q(y)*f*np.sqrt(2*np.pi)*np.exp(y*y/2)).sum()/Z
    latent = np.dot([.2,.8],np.exp(-x*x/2)*Poly(coeff)(x))/Z
    print("Moment tests passed through degree",mdeg,
          "Taylor bias at k=3","%.6g"%abs(observed-latent))
    assert abs(observed-latent)<.005

if __name__=="__main__":
    joint_test()
    adversary()
    inverse()
def merger_example():
    import itertools
    mass = [(5000,5000),(90000,5000),(50000,50000),(90000,90000)]
    eff = np.array([.2,.5,.75,.6])
    pop = np.array([.2,.3,.4,.1])
    raw = eff*pop
    p = .85*raw/raw.sum()+.15/4
    assert abs(raw.sum()-.55)<1e-14
    assert np.allclose(p*8800,np.rint(p*8800))
    for cap in [180,300]:
        feasible = []
        for pair in mass:
            feasible.append([sum(lbl)/2 for lbl in itertools.product([0,1],repeat=2)
                if all(0<=45*m.log(mass0/(10000 if i else 100))<=cap for mass0,i in zip(pair,lbl))])
        l = np.array([min(w) for w in feasible])
        h = np.array([max(w) for w in feasible])
        print("Growth cap",cap,"intrinsic bounds",round(l @ pop,4),round(h @ pop,4))
        if cap==180:
            assert np.allclose(l,h) and abs(h @ pop-.65)<1e-10
        else:
            assert abs(l @ pop-.25)<1e-10 and abs(h @ pop-.65)<1e-10
        # Enumerate vertices of the simultaneous selected-probability box.
        def limits(freq,n):
            delta = m.sqrt(m.log(8/.05)/(2*n))
            lo = np.maximum(0,(freq-delta-.15/4)/.85)
            hi = np.minimum(1,(freq+delta-.15/4)/.85)
            weights = []
            for j in range(4):
                for bits in itertools.product(*[(lo[i],hi[i]) for i in range(4) if i!=j]):
                    v = np.insert(bits,j,1-sum(bits))
                    if np.all(v>=lo-1e-12) and np.all(v<=hi+1e-12):
                        w = v/eff
                        weights.append(w/w.sum())
            return min(l @ w for w in weights),max(h @ w for w in weights)
        for n in (880,8800):
            count = np.array([88,241,442,109]) if n==880 else np.rint(p*n).astype(int)
            assert count.sum()==n
            L,U = limits(count/n,n)
            print("Mock n",n,"95 percent projected bounds","%.5f %.5f"%(L,U))
            assert L<=l @ pop+1e-10 and U>=h @ pop-1e-10

if __name__=="__main__":
    merger_example()
