"""Numerical cross-checks for the directed clock chain. Python 3, NumPy only."""
import itertools as it
from math import sqrt, exp, pi, erfc
import numpy as np

omega = np.exp(2j*pi/3)

def rates(n, a, b, scale=1.):
    ps=[]
    i=2
    while len(ps)<n:
        if all(i%j for j in ps if j*j<=i): ps.append(i)
        i+=1
    r=scale*(1+1/np.sqrt(np.array(ps)))
    h=r*(a/np.arange(1,n+1)+b)
    return r,h

def direct(n,p,r,h,J):
    # Column generator from the action on all matrix units |x><y|.
    W=list(it.product(range(3),repeat=n)); q=len(W)
    ids={x:i for i,x in enumerate(W)}
    def setletter(x,i,s):return x[:i]+(s,)+x[i+1:]
    def energy(x):return J*sum(1 if x[i]==x[i+1] else -.5 for i in range(n-1))
    G=np.zeros((q*q,q*q),complex)
    for x,y in it.product(W,repeat=2):
        col=q*ids[x]+ids[y]
        G[col,col]=-sum(r+h)-1j*(energy(x)-energy(y))
        for i in range(n):
            def add(s,rate):
                G[q*ids[setletter(x,i,s)]+ids[setletter(y,i,s)],col]+=rate
            if x[i]==y[i]:add((x[i]+1)%3,h[i])
            if all(x[j]==y[j] for j in range(max(0,i-1),min(n,i+2))):
                for s in range(3):
                    prob=1/3 if i==0 else (1-p)/3+p*(s==x[i-1])
                    add(s,r[i]*prob)
    def trans(x):return tuple((v+1)%3 for v in x)
    # Shift blocks obtained from three-element orbits.
    eig=[]
    for k in range(3):
        V=np.zeros((q*q,q*q//3),complex)
        for col,(x,y) in enumerate(it.product(W[:q//3],W)):
            for j in range(3):
                V[q*ids[x]+ids[y],col]=omega**(k*j)/sqrt(3)
                x,y=trans(x),trans(y)
        H=V.conj().T@(G@V)
        assert abs(G@V-V@H).max()<1e-12
        eig.append(np.linalg.eigvals(H))
    diag=np.arange(q)*(q+1)
    F=G[np.ix_(diag,diag)].real
    assert abs(F.sum(axis=0)).max()<1e-12
    A=F.copy(); A[0,:]=1
    rho=np.linalg.solve(A,np.eye(q)[0])
    z=np.array([omega**x[-1] for x in W])
    assert rho.min()>0 and abs(z@rho)<1e-12 and abs(F@rho).max()<1e-12
    # Independent Taylor evolution of the direct classical correlation.
    v=rho*z.conj(); total=v.copy()
    for j in range(1,85):
        v=F@v*(.7/j)
        total+=v
    return eig,z@total,np.linalg.eigvals(F)

def values(r,h,charge=None):
    k=np.array(list(it.product([0,1,-1],repeat=len(r))))
    if charge is not None:k=k[k.sum(axis=1)%3==charge]
    return -((k!=0)@r)+(omega**k-1)@h

def match(x,y):
    # Match with multiplicity by augmenting paths, not just nearest distances.
    hit=np.abs(x[:,None]-y[None,:])
    adj=[list(np.where(d<1e-7)[0]) for d in hit]
    owner={}
    def visit(i,seen):
        for j in adj[i]:
            if j in seen:continue
            seen.add(j)
            if j not in owner or visit(owner[j],seen):
                owner[j]=i
                return True
        return False
    assert len(x)==len(y) and all(visit(i,set()) for i in range(len(x)))
    return max(hit[i,j] for j,i in owner.items())

def covariance(r,h,p):
    # Solve stationary pair equations along anti-diagonals.
    n=len(r); d=r+(1-omega)*h
    S=np.zeros((n+1,n+1),complex)
    for a in range(2,2*n+1):
        i=np.arange(max(1,a-n),min(a-1,n)+1)
        j=a-i
        S[i,j]=p*(r[i-1]*S[i-1,j]+r[j-1]*S[i,j-1])/(d[i-1]+d[j-1].conj())
        if a%2==0:S[a//2,a//2]=1
    assert abs(S-S.conj().T).max()<1e-12 and abs(S).max()<1+1e-12
    return S[1:,n].copy()

def corr(t,r,h,p):
    v=covariance(r,h,p)
    rate=max(r+2*h)
    d=1-(r+(1-omega)*h)/rate
    l=p*r[1:]/rate
    # Uniformization. Each factor has infinity norm at most 1.
    pieces=int(t*rate/20)+1; x=t*rate/pieces
    for _ in range(pieces):
        w=exp(-x); s=w*v
        for j in range(1,95):
            y=d*v
            y[1:]+=l*v[:-1]
            v=y;w*=x/j;s+=w*v
        v=s
    return v[-1]

def ratios(ev):
    out=[]
    for z in ev:
        diff=ev-z
        i,j=np.argsort(abs(diff),kind="stable")[[1,2]]
        assert abs(diff[i])>1e-11 and abs(diff[j])>=abs(diff[i])
        out.append(diff[i]/diff[j])
    return np.mean(np.abs(out)),np.mean(np.cos(np.angle(out)))

def integral(tau,a,g):
    # y=tau/(2 sqrt(s)), first passage density becomes 2 exp(-y^2)/sqrt(pi)
    x,w=np.polynomial.legendre.leggauss(180)
    y=(10-tau/2)*(1+x)/2+tau/2
    s=(tau/(2*y))**2
    return (10-tau/2)/sqrt(pi)*np.sum(w*np.exp(-y*y-g*s)*(1-s)**(3*a))

def backward_check():
    rng=np.random.default_rng(5710)
    n,p,t=8,.76,.82
    r,h=rates(n,.55,.33)
    target=corr(t,r,h,p)
    lag=np.full(180000,t); weight=np.ones(len(lag),complex)
    size=len(lag); value=0j; wrong=0j
    for i in range(n-1,-1,-1):
        X=rng.exponential(1/r[i],len(lag))
        met=X>=lag
        value+=sum(weight[met]*np.exp(h[i]*(omega-1)*lag[met]))
        wrong+=sum(weight[met])  # deliberately drop the last segment
        X=X[~met]; Y=rng.exponential(1/r[i],len(X))
        weight=weight[~met]*p*p*np.exp(h[i]*((omega-1)*X+(omega.conjugate()-1)*Y))
        lag=lag[~met]-X+Y
    err=abs(target-value/size); mutant=abs(target-wrong/size)
    print('backward paths vs exact, absolute errors: intact %.6f, missing final phase %.6f'%(err,mutant))
    assert err<.009 and mutant>.04

def run():
    print('All numerical values are diagnostics, not certificates.')
    for n in [2,3]:
        r,h=rates(n,.31,.04)
        base=None
        for p in [.0,.47,1.]:
            e,c,z=direct(n,p,r,h,.83)
            if base is None:base=e
            assert max(match(x,y) for x,y in zip(base,e))<1e-7
            assert match(z,values(r,h))<1e-8
            assert abs(c-corr(.7,r,h,p))<1e-11
        print('full generator',9**n,'all three shift blocks matched with multiplicity, stationary C(.7) matched')
    backward_check()
    print('n=8 diagonal charge 1 | mean abs ratio, mean cos arg | p=.5,1 C(3)')
    for a,b,scale in [(1/3,0,1),(.8,.1,1),(1/3,0,.5)]:
        r,h=rates(8,a,b,scale)
        stats=ratios(values(r,h,1))
        print('a %.5f b %.3f scale %.2f'% (a,b,scale),*(round(float(u),6) for u in stats),
              *(format(corr(3,r,h,p),'.6f') for p in [.5,1.]))
    print('t=sqrt(n) | p=1/2, p=1, p=exp(-1/n), p=1 with b=2/(3n), p=1 with b=.15')
    a=1/3
    for n in [16,64,256,1024]:
        col=[]
        for p,b in [(.5,0),(1,0),(exp(-1/n),0),(1,2/(3*n)),(1,.15)]:
            r,h=rates(n,a,b)
            c=corr(sqrt(n),r,h,p)
            assert abs(c)<=exp(-min(r)*(1-p)*sqrt(n))+1e-12
            assert abs(c)<=exp(-1.5*min(h)*sqrt(n))+1e-12
            col.append(format(c,'.6f'))
        print(n,*col)
    assert abs(integral(1,0,0)-erfc(.5))<1e-10
    print('limits %.6f %.6f %.6f %.6f %.6f'%(0,integral(1,a,0),integral(1,a,2),integral(1,a,2),0))
    print('all checks passed')

if __name__=='__main__':run()
