from refine import *
from time import monotonic
def tryseeds(n,count,seed,path):
    rng=np.random.default_rng(seed)
    t0=monotonic()
    best=1.
    for idx in range(count):
        X=unit(rng.standard_normal((n,3)))
        init=[12,25,45,100,200,500][idx%6]*(n/72)
        ladder=[init]+[k*n/72 for k in (100,400,1500,6000,40000,500000,10000000) if k*n/72>init*1.6]
        y=fit(X,ladder)
        f=distances(y)[0].max()
        if f<best:
            z=fit(y,[2e8,3e9,1e11])
            f=distances(z)[0].max()
            if f>=best:continue
            np.save(path,z)
            best=f
            print('seed',seed,'index',idx,'seconds',round(monotonic()-t0),end=' ')
            rigidity(z,1.e-6)
            if n==72 and f<.9068493:break
            if n==110 and f<.93902631:break
        if idx%100==99:print('iterations',idx+1,int(monotonic()-t0),flush=True)
if __name__=='__main__':tryseeds(*map(int,sys.argv[1:4]),sys.argv[4])
