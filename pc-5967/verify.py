"""PC-5967. Finite independent checks. No network or random sampling."""
from fractions import Fraction as F
from itertools import product
from math import comb, sqrt, log, exp, expm1, log1p, prod
import numpy as np
if not __debug__:
    raise SystemExit('Keep Python assertions enabled.')
P = F(1, 10)
Q = 1-P

def teleports():
    # Spin prepared in |+>, two copies, relative phase (-1)^e.
    # Amplitudes for two unnormalised inputs, omit global normalizations.
    count = 0
    for e,s,u,v in product(range(2),repeat=4):
        for psi in [(1,0),(0,1),(2+3j,4-1j)]:
            raw = [0,0]
            for t in range(2):  # input
                for z in range(2): # emitter and both photons
                    if z != (t^u): continue
                    raw[z] += psi[t]*(-1)**(e*z+s*z+s*z+v*t)
            decoded=[(-1)**(v*t)*raw[t^u] for t in range(2)]
            assert decoded==[(-1)**(e*(t^u))*psi[t] for t in range(2)]
            assert sum(abs(z)**2 for z in raw)==sum(abs(z)**2 for z in psi)
            count += 1
    print('Emission and Bell projection checks:', count)

def law(s,p,D):
    pi=(1-p,p)
    return pi[s[0]]*prod((1-u)*(a==b)+u*pi[b] for u,a,b in zip(D,s,s[1:]))

def zz_strings(d):
    # Enumerate stabilizer products with no X component by Gaussian elimination.
    XZ={}
    for i,j in product(range(d),repeat=2):
        b=lambda x,y:1<<((x%d)*d+y%d)
        x=b(i,j)^b(i+1,j+1)
        z=b(i+1,j)^b(i,j+1)
        pair=(x<<(d*d))|z
        while pair:
            h=pair.bit_length()-1
            if h not in XZ:
                XZ[h]=pair
                break
            pair ^= XZ[h]
    assert len(XZ)==d*d-2
    pure=[w for h,w in XZ.items() if h<d*d]
    assert len(pure)==d-2
    return pure

def direct_torus(p,ds):
    d=4
    D=1<<d
    G=zz_strings(d)
    # Direct quotient by the actual pure-Z stabilizer subgroup.
    stabs=[0]
    for g in G:stabs += [g^s for s in stabs]
    patterns=list(product((0,1),repeat=d))
    diag=[sum(y<<(((j+r)%d)*d+j) for j,y in enumerate((1,)*d)) for r in range(d)]
    bits=[[sum(y<<(((j+r)%d)*d+j) for j,y in enumerate(a)) for a in patterns] for r in range(d)]
    probs=[law(a,p,ds) for a in patterns]
    assert sum(probs)==1
    den=prod([p.denominator]+[p.denominator*u.denominator for u in ds])
    numerator=[int(x*den) for x in probs]
    assert sum(numerator)==den
    rowerr=sum(min(probs[x],probs[x^(D-1)]) for x in range(D)) / 2
    assert set(stabs)=={0,diag[0]^diag[2],diag[1]^diag[3],diag[0]^diag[1]^diag[2]^diag[3]}
    # Full plaquette syndrome, no calls to the row decoder.
    def pt(i,j):return 1<<((i%d)*d+j%d)
    masks=[pt(i,j)^pt(i+1,j+1) for i,j in product(range(d),repeat=2)]
    syndtab=[[sum((bin(w&m).count('1')%2)<<k for k,m in enumerate(masks)) for w in bb] for bb in bits]
    groups={}
    for idx in product(range(D),repeat=d):
        err=sum(bits[r][idx[r]] for r in range(d))
        syn=0
        for r in range(d):syn^=syndtab[r][idx[r]]
        cls=min(err^s for s in stabs)
        dd=groups.setdefault(syn,{})
        dd[cls]=dd.get(cls,0)+prod(numerator[x] for x in idx)
    assert len(groups)==2**(d*d-d) and all(len(dd)==4 for dd in groups.values())
    assert sum(sum(dd.values()) for dd in groups.values())==den**d
    fail=1-F(sum(max(dd.values()) for dd in groups.values()),den**d)
    assert fail==1-((1+(1-2*rowerr)**(d//2))/2)**2
    print('d=4 full 65536 histories, refresh',*[str(x) for x in ds],'failure',fail)

def paths(p,ds):
    q=1-p
    c=2*sqrt(float(p*q))
    h=log(q/p)
    rho=[sqrt(float((1-p*t)*(1-q*t)))+c*float(t)/2 for t in ds]
    cost=-log(c)-sum(map(log,rho))
    js=[log((1-p*t)/(1-q*t)) for t in ds]
    rr=[c*float(t)/r for t,r in zip(ds,rho)]
    err=aff=weighted=0.
    for s in product((0,1),repeat=len(ds)+1):
        a=law(s,p,ds)
        b=law(tuple(1-x for x in s),p,ds)
        if not a:
            assert not b
            continue
        z=[1-2*x for x in s]
        ll=h*(z[0]+z[-1])/2+sum(j*(u+v)/2 for j,u,v in zip(js,z,z[1:]))
        assert abs(ll-log(a/b))<1e-11
        w=0.5*prod((1-r)*(u==v)+r/2 for r,u,v in zip(rr,s,s[1:]))
        weight=sqrt(float(a*b))
        assert abs(weight-exp(-cost)*w)<2e-14
        err+=float(min(a,b))/2
        aff+=weight
        weighted+=w*exp(-abs(ll)/2)
    assert abs(aff-exp(-cost))<1.e-12 and abs(err-aff*weighted/2)<1.e-12
    return err

def logical(n,e):
    if e==0.5: return .75
    odd=-.5*expm1((n//2)*log1p(-2*e))
    return odd*(2-odd)

def homogeneous(d,u,p):
    # Sum the probability of all words by first bit, last bit and Hamming weight.
    q=1-p
    x=np.zeros((2,2,d+1))
    x[0,0,0],x[1,1,1]=q,p
    for _ in range(d-1):
        y=np.zeros_like(x)
        y[:,0,:]=(1-p*u)*x[:,0,:]+q*u*x[:,1,:]
        y[:,1,1:]=p*u*x[:,0,:-1]+(1-q*u)*x[:,1,:-1]
        x=y
    assert abs(x.sum()-1)<5.e-11
    # All paths within a bin have the same complement likelihood ratio.
    return np.minimum(x,x[::-1,::-1,::-1]).sum()/2

def tests():
    teleports()
    for d in [4,6,8,10,12]: zz_strings(d)
    print('Toric stabilizer ranks and pure Z dimensions checked for d=4,6,8,10,12.')
    for ds in [[F(1)]*3,[F(0),F(1,3),F(1)],[F(1,5),F(1,7),F(3,5)]]:
        direct_torus(P,ds)
    checks=0
    for p in (P,F(1,3),F(499,1000),F(1,2)):
        for ds in ([],[F(0),F(1,7),F(1),F(1,5),F(2,3),F(1),F(0),F(9,11)],*[ [u]*9 for u in (F(0),F(1),F(1,9),F(7,11))]):
            exact=paths(p,ds)
            if ds and len(set(ds))==1:
                assert abs(exact-homogeneous(len(ds)+1,float(ds[0]),float(p)))<1e-12
            checks+=1
    print('Path likelihood, affinity and fair-refresh tilt tests:',checks)
    k=25
    e=sum(comb(k,j)*P**j*Q**(k-j) for j in range(k//2+1,k+1))
    assert e==paths_shortcut(k,P)
    print('One long block, 24 singletons, d=T=100, p=0.1')
    print('ML row error', e, 'ML memory %.10g   blind majority %.10g'%(logical(10000,float(e)),logical(10000,float(P))))
    print('Uniform refresh u = lambda log(d)/d, p=.1, T=d')
    print('lambda    d     memory-failure    row-error * exp(I) * sqrt(1+I)')
    for lam in [5,10,15]:
        for d in [128,512,2048,4096]:
            u=lam*log(d)/d
            assert 0<=u<=1
            e=homogeneous(d,u,.1)
            R=sqrt((1-.1*u)*(1-.9*u))+.3*u
            cost=-log(.6)-(d-1)*log(R)
            print('%4d %6d      %.8g        %.8g'%(lam,d,logical(d*d,e),e*exp(cost)*sqrt(1+cost)))

def paths_shortcut(k,p):
    # Complement testing between two Binomial count laws, including possible ties.
    co=[comb(k,j)*p**j*(1-p)**(k-j) for j in range(k+1)]
    return sum(min(x,y) for x,y in zip(co,co[::-1]))/2

if __name__=='__main__':
    tests()
