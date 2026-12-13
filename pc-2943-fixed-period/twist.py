"""Check moving the origin in the transfer calculation, by direct projection.

These are finite-dimensional tests. The Fourier labels here are for the fast
angles, separate from the spatial Fourier transform. Use a nonsymmetric test
array so an erroneous sign or missing relabeling is detectable.
"""
import itertools
import numpy as np
if not __debug__:
    raise SystemExit("Use assertions")
rng=np.random.default_rng(7142943)
worst=0.0
count=0
for N in [3,4,5]:
    # Partial Fourier label set closed under translations and doubling pullback.
    labels=[v for v in itertools.product(range(-2,3),repeat=N) if sum(map(abs,v))<=3]
    inds={x:i for i,x in enumerate(labels)}
    dim=len(labels)
    perms=[np.array([inds[u[a:]+u[:a]] for u in labels]) for a in range(N)]
    def shift(arr,a):
        # Output label v reads input label sigma_{-a} v
        return arr[perms[a%N]]
    def transfer(arr):
        out=np.zeros_like(arr)
        for u,i in inds.items():
            v=tuple(2*l for l in u)
            if v in inds:
                out[i]=arr[inds[v]]
        return out
    pairs=[]
    for j in range(N):
        data=[]
        for r in (-2,-1,1,2):
            idx=[]
            for u,i in inds.items():
                v=list(u)
                v[j]+=r
                if tuple(v) in inds:
                    idx.append([inds[tuple(v)],i])
            data.append((np.array(idx).T,0.5 if abs(r)==1 else 0.25))
        pairs.append(data)
    def b(v,j):
        out=np.zeros_like(v)
        for (dest,source),val in pairs[j]:
            out[dest]+=val*v[source]
        return out

    xi=2*np.pi*np.arange(N)/N
    vals=np.fft.ifft(np.sqrt(1+2*(1-np.cos(xi)))).real
    R=np.array([[0,1],[-1,0]])
    Om=np.array([np.roll(vals,j) for j in range(N)])
    B=np.kron(Om,R)
    shape=(dim,2*N,2*N)
    X=rng.normal(size=shape)+1j*rng.normal(size=shape)
    ax=B@X-X@B
    mx=np.zeros_like(X)
    for j in range(N):
        d=2*j+1
        mx[:,d,:]+=1j*b(X[:,d,:],j)
        mx[:,:,d]-=1j*b(X[:,:,d],j)
    for k in xi:
        def project(Y):
            # Compute the push of each label explicitly by shifting its site names.
            h=np.zeros((N,dim,2,2),complex)
            for x in range(N):
                z=np.exp(-1j*k*x)
                for d in range(N):
                    y=(x+d)%N
                    h[d,perms[x]]+=z*Y[:,2*x:2*x+2,2*y:2*y+2]
            return h
        h=project(X)
        A=np.zeros_like(h)
        M=np.zeros_like(h)
        for d in range(N):
            for a in range(N):
                A[d]+=vals[a]*(np.exp(1j*k*a)*(R@shift(h[(d-a)%N],a))-h[(d+a)%N]@R)
            M[d,:,1,:]+=1j*b(h[d,:,1,:],0)
            M[d,:,:,1]-=1j*b(h[d,:,:,1],d)
        fx=np.stack([transfer(hd) for hd in h])
        for lhs,rhs in [(A,project(ax)),(M,project(mx)),(fx,project(transfer(X)))]:
            err=np.max(np.abs(lhs-rhs))
            assert err<1e-10,(N,k,err)
            worst=max(worst,err)
            count+=1
    print("ring size",N,"phase labels",dim,"spatial modes",N)
print("intertwining tests",count,"all within 1e-10:",bool(worst<1e-10))
