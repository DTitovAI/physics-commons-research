"""Deterministic finite-state checks for the coupling argument. Python 3 + NumPy."""
import numpy as np
from itertools import product
from math import exp, comb, log, sqrt

def close(x,y):
    np.testing.assert_allclose(x,y,atol=2e-10,rtol=3e-9)

def semigroup(Q,t):
    # Q is one attempted update, including holding.
    n=round(log(Q.shape[0],2))
    z=t*n
    w=exp(-z)
    R=np.eye(len(Q))
    out=w*R
    for i in range(1,180):
        R=R@Q
        w*=z/i
        out+=w*R
    close(out.sum(axis=1),1)
    return out

def pair_disagreement(q,t):
    # Backward evolution of the indicator of unequal configurations on pairs.
    n=len(q[0])
    m=len(q)
    I=np.arange(m)
    table=[]
    for j in range(n):
        a=q[:,j]
        pp=np.minimum(a[:,None],a[None,:])
        mm=1-np.maximum(a[:,None],a[None,:])
        pm=np.maximum(a[:,None]-a[None,:],0)
        mp=pm.T
        plus=I|(1<<j)
        minus=I&~(1<<j)
        for x,y,h in ((plus,plus,pp),(minus,minus,mm),(plus,minus,pm),(minus,plus,mp)):
            table.append((m*x[:,None]+y[None,:],h/n))
    w=exp(-t*n)
    G=1-np.eye(m)
    H=w*G
    for i in range(1,180):
        G=sum(h*G.ravel()[indices] for indices,h in table)
        w*=t*n/i
        H+=w*G
    close(H,H.T)
    close(H.diagonal(),0)
    return H

def run(n,edges,beta,t):
    m=2**n
    ids=np.arange(m)
    S=2*((ids[:,None]>>np.arange(n))&1)-1
    J=np.zeros((n,n))
    for i,j,c in edges:
        J[i,j]+=c
        J[j,i]+=c
    pi=np.exp(beta*(S*(S@J)).sum(axis=1)/2)
    pi/=pi.sum()
    q=1/(1+np.exp(-2*beta*(S@J)))
    Q=np.zeros((m,m))
    for j in range(n):
        Q[ids,ids|(1<<j)]+=q[:,j]/n
        Q[ids,ids&~(1<<j)]+=(1-q[:,j])/n
    close(pi[:,None]*Q,(pi[:,None]*Q).T)
    L=n*(Q-np.eye(m))
    P=semigroup(Q,t)
    D=pair_disagreement(q,t)
    e=D.mean()
    if beta==0:
        close(e,1-(1-exp(-t)/2)**n)
    # Exact single-attempt insertion rate under the shared maps.
    rate=n*(Q*D).sum()/m
    assert rate<=3*n*e+1e-12
    nu=np.ones(m)/m
    mu=nu@P
    close(mu,mu[::-1])
    assert np.linalg.norm(mu@semigroup(Q,1)-mu,ord=1)/2<=3*n*e+1e-10
    w=np.sqrt(mu/pi)
    energy=lambda v: -np.dot(v*pi,L@v)
    ent=lambda p: p@np.log(p/pi)
    diss=-(mu@L)@np.log(mu/pi)
    assert diss+1e-10>=4*energy(w)
    assert ent(mu)>=ent(mu@P)-1e-10
    order=mu[:,None]*P
    geom=np.sqrt(order*order.T)
    close(geom,(pi*w)[:,None]*P*w[None,:])
    assert 1-geom.sum()<=t*energy(w)+1e-10
    max_error=0.
    for mask in range(1,m):
        F=S[:,(mask>>np.arange(n))%2==1].sum(axis=1)
        h=mask.bit_count()
        V=mu@(F*F)
        a=F@order@F
        g=F@geom@F
        max_error=max(max_error,abs(a-g))
        assert abs(a)<=2*h*h*(1+3*n*t)*e+1e-10
        assert abs(a-g)<=h*h*t*energy(w)+1e-10
        assert g+1e-10>=V*exp(-t*energy(F*w)/V)
        assert energy(F*w)<=(sqrt(2*h)+h*sqrt(max(0,energy(w))))**2+1e-10
    return e,rate,max_error

def cluster():
    # Three internal vertices, a frustrated triangle, two fixed exterior spins.
    edges=[(0,1),(1,2),(2,0),(0,3),(1,4),(2,4)]
    configs=np.array(list(product((-1,1),repeat=3)))
    p=1-exp(-2*.52)
    def direct(sign,boundary):
        z=np.column_stack((configs,np.tile(boundary,(8,1))))
        law=np.exp(.52*sum(s*z[:,i]*z[:,j] for s,(i,j) in zip(sign,edges)))
        return law/law.sum()
    rows=0
    wired=direct([1]*6,[1,1])@configs
    for sign in product((-1,1),repeat=len(edges)):
        margs=[]
        for bd in product((-1,1),repeat=2):
            spin=np.column_stack((configs,np.tile(bd,(8,1))))
            compatible=np.array([spin[:,i]*spin[:,j]==s for s,(i,j) in zip(sign,edges)])
            weights=np.zeros(8)
            for mask in range(1<<6):
                ind=np.array([(mask>>j)&1 for j in range(6)],dtype=bool)
                b=mask.bit_count()
                weights+=p**b*(1-p)**(6-b)*np.all(compatible[ind],axis=0)
            close(weights/weights.sum(),direct(sign,bd))
            margs.append(direct(sign,bd)@configs)
            rows+=1
        assert (np.ptp(margs,axis=0)/2<=wired+1e-10).all()
    return rows

def main():
    ring=[(0,1,1),(1,2,-1),(2,3,1),(3,0,1)]
    aligned=[(x,y,1) for x,y,_ in ring]
    ladder=[(0,1,1),(1,2,-1),(3,4,1),(4,5,1),(0,3,-1),(1,4,-1),(2,5,1)]
    for n,edges,beta,t in ((4,ring,0.,1.7),(4,ring,.68,2.1),(4,aligned,.68,1.3),(6,ladder,.37,3.1)):
        e,r,g=run(n,edges,beta,t)
        print('spins %d beta %.2f time %.1f: e=%.8f insertion=%.8f bridge error=%.8f'%(n,beta,t,e,r,g))
        if edges==aligned:assert g>1e-6  # the two correlations need not be equal
    print('Signed boundary expansions matched:',cluster())
    # A separate normalization check in discrete time at beta=0.
    for n in range(2,10):
        t=3*n
        prob=sum(comb(n,j)*(-.5)**j*(1-j/n)**t for j in range(n+1))
        dist=np.array([comb(n,j)*.5**n for j in range(n+1)])
        for _ in range(t):
            go=dist*np.arange(n+1)/n
            dist=dist-go+np.roll(go,-1)
        close(prob,dist[0])
    print('Coupon-collector normalizations OK')

if __name__=='__main__':main()
