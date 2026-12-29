"""Exact checks for the common diagonal result. Valid on standard Python."""
import sys, pathlib, hashlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent))
from cone import rays, partitions, gap, F, lin
tests=[(1,1,1),(2,1,0),(3,2,1),(1,1,0),(3,2,0),(4,3,1),(5,3,1),(3,1,1)]
def fingerprint(arr):
    return hashlib.sha256(''.join(','.join(map(str,t))+'\n' for t in sorted(arr)).encode()).hexdigest()
if __name__=='__main__':
    pp=list(partitions())
    assert len(set(pp))==len(pp)==280
    allp=set()
    n=0
    for P in pp:
        R=rays(P,tests)
        assert len(set(R))==len(R)>0
        for p in R:
            assert p[-1]>=0 and p[0]>0 and sorted(p,reverse=True)==list(p)
            assert len(set(sum(p[k] for k in h) for h in P))==1
            assert gap(p)<=F(189,256)
        n+=len(R)
        allp.update(R)
    best=max(allp,key=gap)
    assert gap(best)==F(189,256)
    print('Ordered triples partitions:',len(pp))
    print('Rays with multiplicity and unique:',n,len(allp))
    print('Max order and excess:',best,gap(best))
    print('Spectra SHA256:',fingerprint(allp))
    bad=(7,7,7,7,7,7,2,2,2)
    assert sum(bad[::3])==sum(bad[1::3])==sum(bad[2::3])
    assert gap(bad)>F(3,4) and bad in rays(((0,3,6),(1,4,7),(2,5,8)),tests[:3])
    print('Removing five outer tests fails the bound as expected.')
