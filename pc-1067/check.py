"""Independent finite-ring checks of the sector reduction and two illustrative states."""
import json
from itertools import combinations, product
from collections import Counter
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply


def direct(L, M):
    # Local basis 0,1,2 = hole, up, down. No mapping or twists in this calculation.
    basis=[]
    for pos in combinations(range(L),M):
        for colors in product((1,2),repeat=M):
            s=[0]*L
            for j,a in zip(pos,colors):
                s[j]=a
            basis.append(tuple(s))
    lookup={s:i for i,s in enumerate(basis)}
    r,c=[],[]
    for i,s in enumerate(basis):
        for j in range(L):
            k=(j+1)%L
            if bool(s[j])!=bool(s[k]):
                v=list(s)
                v[j],v[k]=v[k],v[j]
                r.append(lookup[tuple(v)])
                c.append(i)
    H=coo_matrix((-np.ones(len(r)),(r,c)),shape=(len(basis),)*2).tocsr()
    assert (H-H.T).nnz==0
    obs=np.array([bool(s[0]) and bool(s[1]) for s in basis],float)
    return H,obs,lookup


def twist(L,M,w):
    h=np.zeros((L,L),complex)
    for j in range(L-1):
        h[j+1,j]=h[j,j+1]=-1
    h[0,-1]=-w*(-1)**(M-1)
    h[-1,0]=h[0,-1].conjugate()
    return np.linalg.eigh(h)


def test_twist(L,M):
    H,A,index=direct(L,M)
    # Choose two different position patterns in a coherent superposition,
    # and a colour word whose rotation orbit has maximal possible length M.
    pos=[list(range(M)),list(range(0,2*M,2))]
    amps=np.array([1,1j])/np.sqrt(2)
    errors=[]
    for k in range(M):
        w=np.exp(2j*np.pi*k/M)
        u=np.zeros(len(index),complex)
        for j in range(M):
            for sites,a in zip(pos,amps):
                s=[0]*L
                for l,x in enumerate(sites):
                    s[x]=1+(l==j)
                u[index[tuple(s)]]=a*w**(-j)/np.sqrt(M)
        assert abs(np.linalg.norm(u)-1)<1e-12
        e,U=twist(L,M,w)
        times=np.linspace(0,5.25,8)
        full=expm_multiply(-1j*H,u,start=0,stop=times[-1],num=len(times))
        dest=np.array([[0,1,*ys] for ys in combinations(range(2,L),M-2)])
        for t,y in zip(times,full):
            G=(U*np.exp(-1j*e*t))@U.conj().T
            z=sum(a*np.linalg.det(G[dest][:,:,sites]) for sites,a in zip(pos,amps))
            errors.append(float(abs(np.sum(A*abs(y)**2)-np.vdot(z,z).real)))
    assert max(errors)<5e-12
    return dict(L=L,M=M,dimension=len(index),tests=len(errors),max_error=max(errors))


def cumsum_window(L,T,start):
    w=4*np.cos(2*np.pi*(np.arange(L)+.19)/L)
    w=w[abs(w)>1.e-11]
    delta=w[:,None]-w[None,:]
    # Integral of the finite spectral sum, including coincident frequencies.
    val=(np.sinc(T*delta/(2*np.pi))*np.cos((start+T/2)*delta)).sum()/(4*L*L)
    assert -1e-12<=val<=.25+1e-12
    return float(val)


def example():
    L=8
    M=4
    H,A,index=direct(L,M)
    colors=list(product((1,2),repeat=M))
    points=Counter()
    for parts in product(((1,1,0,0),(0,0,1,1)),repeat=2):
        for j in range(4):
            points[tuple(np.flatnonzero(np.roll(sum(parts,()),j)))]+=1
    n=sum(points.values())
    v0=sum(count for pos,count in points.items() if 0 in pos and 1 in pos)/n
    assert v0==5/16
    # Multiplicities of cyclic spin shifts by an explicit permutation matrix.
    rot=np.array([[int(a==b[-1:]+b[:-1]) for b in colors] for a in colors])
    mult=Counter(int(round(M*np.angle(w)/(2*np.pi)))%M for w in np.linalg.eigvals(rot))
    t=1.125
    theo=0.
    for k,count in mult.items():
        e,U=twist(L,M,np.exp(2j*np.pi*k/M))
        G=(U*np.exp(-1j*e*t))@U.conj().T
        for pos,hits in points.items():
            C=G[:2,pos]
            theo+=count*hits*np.linalg.det(C@C.conj().T).real/(n*len(colors))
    # Direct mixed-state calculation on all distinct classical input words.
    v=np.zeros((len(index),len(points)*len(colors)),complex)
    for j,(pos,word) in enumerate(product(points,colors)):
        s=[0]*L
        for p,a in zip(pos,word): s[p]=a
        v[index[tuple(s)],j]=np.sqrt(points[pos]/(n*len(colors)))
    u=expm_multiply(-1j*t*H,v)
    directval=float(np.sum(A[:,None]*abs(u)**2))
    assert abs(theo-directval)<5e-12
    return dict(at_zero=v0,time=t,sector=float(theo),direct=directval)


if __name__=='__main__':
    print(json.dumps(dict(sectors=[test_twist(6,2),test_twist(7,3),test_twist(8,4)],
        homogeneous=example(),
        period_two=[dict(L=L,T=T,start=u,mean_square=cumsum_window(L,T,u))
           for L in (48,128) for T in (8,100,1000) for u in (0.,L/4.,5000.)]),indent=2))
