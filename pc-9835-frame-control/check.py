"""Independent small-dimensional checks, not a proof for all n. Python + NumPy."""
from math import cos, sin, pi, log, sqrt
from itertools import product
import numpy as np

rng = np.random.default_rng(9835)
def check(x,y):
    np.testing.assert_allclose(x,y,rtol=2e-10,atol=5e-11)

def trial(n):
    d=2**n
    def comm(a,b):
        c=((a//d)&b)^((b//d)&a)
        return bin(c).count('1')%2==0
    # All maximal commuting subspaces via extensions over F_2.
    groups={(0,):()}
    for _ in range(n):
        grown={}
        for L,gen in groups.items():
            for v in range(1,d*d):
                if v not in L and all(comm(v,w) for w in gen):
                    key=tuple(sorted(L+tuple(v^x for x in L)))
                    grown[key]=gen+(v,)
        groups=grown
    assert len(groups)=={1:3,2:15,3:135}[n]
    I=np.eye(2)
    X=np.array([[0,1],[1,0]])
    Z=np.diag([1,-1])
    basis=[I,X,Z,1j*X@Z]
    def pauli(v):
        M=np.eye(1)
        for j in range(n):
            M=np.kron(M,basis[((v>>j)&1)+2*(((v//d)>>j)&1)])
        return M
    P=np.array([pauli(v) for v in range(d*d)])
    # Nondegenerate sums give simultaneous eigenbases directly.
    U=np.array([np.linalg.eigh(sum(2**j*P[v] for j,v in enumerate(gen)))[1].conj().T
                for gen in groups.values()])
    incidence=np.zeros((len(groups),d*d))
    for row,L in enumerate(groups):
        incidence[row,list(L[1:])]=1
    check(incidence[:,1:].mean(axis=0),1/(d+1))
    chi=np.array([[1 if comm(v,w) else -1 for w in range(d*d)] for v in range(d*d)])
    rho=rng.normal(size=d)+1j*rng.normal(size=d)
    mu=(d-1)/(d+1)
    def var(M):
        return 2*d*((d+1)*M-2*d)/((d+1)**2*(d+2))
    def coeff(v):
        return (v.conj()@(P@v).T).real
    for ket in (np.eye(d)[0],np.eye(d)[0]+np.eye(d)[-1],rho):
        ket=ket/np.linalg.norm(ket)
        a=coeff(ket)
        M=sum(a**4)
        check(chi@(a*a),d*a*a)
        probs=abs(U@ket)**2
        J=d*(probs**2).sum(axis=1)-1
        check(J,incidence@(a*a))
        check([J.mean(),J.var(),d*d*(probs**3).sum(axis=1).mean()],
              [mu,var(M),6*d*d/((d+1)*(d+2))])
        moments=[]
        measured=[]
        cross_second=[]
        for i,axis in enumerate(P[1:],1):
            R=cos(pi/8)*P[0]-1j*sin(pi/8)*axis
            rotated=R@ket
            # Axis-dependent Pauli before and after, plus a sign choice.
            before=P[(7*i+1)%(d*d)]
            after=P[(3*i+2)%(d*d)]
            noisy=after@(R if i%3 else R.conj().T)@before@ket
            moment=sum(coeff(noisy)**4)
            check(moment,sum(coeff(rotated)**4))
            moments.append(moment)
            vals=d*(abs(U@noisy)**4).sum(axis=1)-1
            measured.extend(vals)
            noisy_law=abs(U@noisy)**2
            cross_second.extend(d*d*(noisy_law*probs**2).sum(axis=1))
        assert np.mean(cross_second)<=6*d*d/((d+1)*(d+2))+1e-10
        kappa=d*(d+3)/(4*(d*d-1))
        expected=(1-kappa)*M+kappa*4*d/(d+3)
        check(np.mean(moments),expected)
        check([np.mean(measured),np.var(measured)],[mu,var(expected)])
        if abs(M-d)<1e-8:
            # Deliberately omit the mixed term 3 a^2 b^2 on a second step.
            wrong=expected-d*d*(expected-1)/(4*(d*d-1))
            right=(1-kappa)*expected+kappa*4*d/(d+3)
            assert abs(wrong-right)>0.01
    print(f'n={n}, {len(groups)} bases, {d*d-1} axes, 3 inputs: moments and injected faults OK')

def S(p,q): return len(p)*p@q-1
def T(p,q): return abs(p-q).sum()/2

def lower_test():
    # A local involution, unitarily equivalent to Z on the first qubit.
    d=8
    mu=(d-1)/(d+1)
    a=sqrt(mu/3)
    c=np.repeat([3*a,-a,-a,-a],2)
    p=(1+c)/d
    losses=[]
    for v in [1/4,1/8,1/16,1/32,1/64]:
        alpha=sqrt(1-v*v/mu)
        q=(1+alpha*c+v*np.tile([1,-1],4))/d
        check([S(p,p),S(q,q),S(p,q),T(p,q)],[mu,mu,mu*alpha,v/2])
        x,y=np.sqrt(p),np.sqrt(q)
        U,_=np.linalg.qr(np.column_stack((x+y,x-y,np.eye(8))),mode="complete")
        D=U[:,[0,2,3,4,1,5,6,7]].T
        Z=np.diag([1]*4+[-1]*4)
        check(D.T@D,np.eye(8))
        check(D.T@Z@D@x,y)
        check(D.T@Z@D@y,x)
        probs=lambda w:np.array([w[:2].sum(),w[2:].sum()])
        loss=(np.sqrt(probs(p))-np.sqrt(probs(q)))**2
        losses.append(loss.sum()/2)
        assert d*d*(q@p**2)<9
    ratios=np.array(losses[:-1])/losses[1:]
    assert np.all((ratios>15)&(ratios<18))
    print('Single Pauli swap OK. Last affinity-loss ratio at halved v: %.5f'%ratios[-1])

def examples():
    p=np.array([.5,0,.5,0])
    q=np.array([1.,0,0,0])
    check([S(p,p),S(p,q),T(p,q),S(q,q)],[1,1,.5,3])
    for d,v in product((8,16,128),(.04,.25,.5)):
        mu=(d-1)/(d+1)
        a=sqrt((mu-v*v)/3)
        p=np.array([(1+(3*a if j<d//8 else -a)+sign*v)/d
                    for j in range(d//2) for sign in (1,-1)])
        q=p.reshape(-1,2)[:,::-1].flatten()
        assert p.min()>=0
        check([p.sum(),S(p,p),S(q,q),S(p,q),T(p,q)],[1,mu,mu,mu-2*v*v,v])
    print('Local blind spot and 9 equality cases OK')
    # Finite-history bound versus direct simplex lattice.
    p=np.array([.53,.25,.15,.07])
    q=np.array([np.roll(p,i) for i in range(3)])
    scores=np.array([S(p,v) for v in q])
    lo,hi=.05,.19
    points=[v for s,v in zip(scores,q) if lo<=s<=hi]
    for i,j in product(range(3),repeat=2):
        for b in (lo,hi):
            if scores[i]<b<scores[j]:
                t=(b-scores[i])/(scores[j]-scores[i])
                points.append((1-t)*q[i]+t*q[j])
    true=max(T(p,v) for v in points)
    M=300
    weights=np.array([[i,j,M-i-j] for i in range(M+1) for j in range(M+1-i)])/M
    keep=(lo<=weights@scores)&(weights@scores<=hi)
    approx=(abs(weights[keep]@q-p).sum(axis=1)/2).max()
    assert approx<=true+1e-12 and true-approx<.004
    print('History hull: sharp %.7f, mesh %.7f'%(true,approx))
    d=2**28
    s=48
    eta=delta=.01
    tau=.0005
    cap=12
    shots=10**6
    kappa=d*(d+3)/(4*(d*d-1))
    M=4*d/(d+3)+(1-kappa)**s*(d-4*d/(d+3))
    V=2*d*((d+1)*M-2*d)/((d+1)**2*(d+2))
    L=.96-cap*sqrt(log(1/delta)/(2*shots))-cap*tau
    bound=tau+sqrt(((d-1)/(d+1)+sqrt(V/eta)-L)/2)
    assert 0<bound<.21
    print('Illustration only (hypothetical capped score 0.96): V=%.9g, L=%.8f, TV<=%.8f'%(V,L,bound))

if __name__=='__main__':
    for n in range(1,4): trial(n)
    lower_test()
    examples()

# Classical feedback counterexample from community review 2590.
def frame_control():
    X = np.array([[0,1],[1,0]],complex)
    Y = np.array([[0,-1j],[1j,0]])
    Z = np.diag([1.,-1.])
    I = np.eye(2)
    P = (I,X,Y,Z)
    R = (I-1j*Z)/np.sqrt(2.)
    initial = (I+X)/2
    def ymean(u):
        return float(np.trace(Y @ u @ initial @ u.conj().T).real)
    def evolve(t,r,sign):
        error = I if sign==1 else Z
        return ymean(r @ error @ r @ t @ R @ t)
    active = [evolve(t,r,1 if j in (0,3) else -1)
              for j,t in enumerate(P) for r in P]
    independent = [evolve(t,r,s) for t,r,s in product(P,P,(-1,1))]
    paulionly = [ymean(t @ r) for t,r in product(P,P)]
    np.testing.assert_allclose(active,np.ones(16),atol=1e-12)
    assert abs(np.mean(independent))<1e-12 and max(map(abs,paulionly))<1e-12
    print('Two identities, Y mean: reused frame bit 1, independent bit 0, every Pauli insertion history 0')
frame_control()
