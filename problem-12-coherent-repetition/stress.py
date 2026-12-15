"""Auxiliary fixed-seed numerical tests. No benchmark states or checker are used."""
import numpy as np

rng = np.random.default_rng(194372)
adj = lambda x: x.conj().T
paulis = [np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]


def stine(u, q, tp):
    a=1-2*q
    b=1-4*q if tp else a*a
    ps=[(1+2*a+b)/4,(1-b)/4,(1-b)/4,(1-2*a+b)/4]
    return np.stack([np.sqrt(max(0,p))*(P@u) for p,P in zip(ps,paulis)],axis=1)


def spec(m):
    vals,v=np.linalg.eigh(m)
    use=vals>1e-10
    return vals[use],v[:,use]


def logder(m,b):
    e,u=np.linalg.eigh(m)
    d=e[:,None]-e
    w=np.empty_like(d)
    np.divide(np.log(e[:,None])-np.log(e),d,out=w,where=abs(d)>1e-12)
    w=np.where(abs(d)>1e-12,w,2/(e[:,None]+e))
    return u@(w*(adj(u)@b@u))@adj(u)


def check_letters(B,v,tp,q):
    a=1-2*q
    b=1-4*q if tp else a*a
    dstar=np.sqrt(1-(.5436890126920764 if tp else .6)**2)
    zeta=max(0,min(1-2*a*a+(1-b)*(1+b-2*a*a)*dstar/(1-b*b),1/5000))
    s=np.linspace(0,1,17)
    def vals(m,n):
        x,l=spec(m);y,r=spec(n)
        return np.sum((x[None,:,None]**s[:,None,None])*
            (y[None,None,:]**(1-s[:,None,None]))*(abs(adj(l)@r)**2),axis=(1,2))
    Z=vals(*[x@adj(x) for x in B])
    Y=vals(*[adj(x)@x for x in B])
    assert np.min(Z-Y)>=max(zeta*v,v*v/5000)/25-1e-11
    h0=1-2*a*a+(1-b)*(1+b-2*a*a)*dstar/(1-b*b)
    assert np.min(Z)-Y[8]>=max(0.5*min(h0*(1-b*b),.01)*v,v*v/200)-1e-11


def check_blocks(U,V,p,h):
    C=p*U@adj(U);F=(1-p)*V@adj(V);X=np.sqrt(p*(1-p))*U@adj(V)
    S=C+F
    M=S+h*(X+adj(X))
    z=np.trace(M).real
    eta=1-h*h
    pur=np.vstack([np.sqrt(p)*U+np.sqrt(1-p)*h*V,np.sqrt((1-p)*eta)*V])/np.sqrt(z)
    rb=pur@adj(pur)
    bracket=np.trace(C@logder(M,F)-adj(X)@logder(M,X)).real
    lhs=1-np.trace(rb@logder(np.kron(np.eye(2),M/z),rb)).real
    assert abs(lhs-2*eta*bracket/z)<2e-10
    def ent(m):
        e=spec(m)[0]
        return -np.sum(e*np.log(e))
    assert ent(rb)-ent(M/z)>=lhs-1e-8
    for t in (1e-10,1e-3,.1):
        b=S+t*np.eye(len(S))
        l,w=np.linalg.eigh(b)
        T=(w*l**(-.5))@adj(w)
        e,u=np.linalg.eigh(T@(M+t*np.eye(len(M)))@T)
        c,f,x=(adj(u)@T@a@T@u for a in (C,F,X))
        y=c+h*(x+adj(x))+h*h*f
        zz=x+h*f
        mask=np.minimum(e[:,None],e)<.25
        d=e[:,None]*e
        cost=(c*f.T-abs(x)**2).real/d
        cost2=(y*f.T-abs(zz)**2).real/d
        assert abs(cost[mask].sum()-cost2[mask].sum())<2e-7
        assert cost[mask].sum()>=-25*np.sum(1/e[e<.25])-1e-7
        assert cost[~mask].sum()>=np.trace(c@f).real/2-80*np.linalg.norm(x)**2-1e-7
    return bool(mask.any())


def random_signal():
    u=rng.normal(size=2)+1j*rng.normal(size=2)
    return u/np.linalg.norm(u)


for tp,lo,hi in [(False,(1-np.sqrt(.6))/2,(1-1/np.sqrt(2))/2),
                 (True,.1140777468269809,1/6)]:
    for m in range(1500):
        q=[lo,hi,rng.uniform(lo,hi)][m%3]
        u=random_signal();v=random_signal()
        check_letters([stine(z,q,tp) for z in [u,v]],1-abs(np.vdot(u,v))**2,tp,q)
    for m in range(80):
        q=[lo,hi,rng.uniform(lo,hi)][m%3]
        U,V=[np.kron(stine(random_signal(),q,tp),stine(random_signal(),q,tp)) for i in range(2)]
        check_blocks(U,V,[1e-7,.5,.999][m%3],[0,.52,.999999,.99][m%4])
print('3000 letter pairs x 17 parameters, 160 coherent block tests passed')
# Exercise the small-eigenvalue mask explicitly on a nearly cancelling block.
x=np.diag([.8,.6])
assert check_blocks(x,-x,.5,.99999)
print('near-cancellation mask passed')
