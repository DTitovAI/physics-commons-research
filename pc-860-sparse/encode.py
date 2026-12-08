"""Build and check a binary support and its phases for the ququart encoder."""
import itertools, json
from pathlib import Path

ROWS = (3043,2239,1636,1013,2605,10,21,34,68)
EDGES = ((1,6),(2,7),(2,8),(3,8),(4,5),(4,7),(4,8))
def linear(t):
    a=0
    for i,z in enumerate(ROWS):
        if t>>i&1:a ^= z
    return a
def quadratic(t):
    return sum(((t>>i)&(t>>j)&1) for i,j in EDGES)%2

def build(verbose=True):
    L=[linear(t) for t in range(512)]
    assert len(set(L))==512 and all(0<=x<4096 for x in L)
    for i,j in itertools.combinations(range(6),2):
        mask=(3<<(2*i)) | (3<<(2*j))
        u,=[t for t in range(1,32) if not (L[t]&mask)]
        v,=[t for t in range(1,512) if not (L[t]&~mask)]
        assert u!=v
        val=quadratic(u)^quadratic(v)^quadratic(u^v)
        assert val==1
        if verbose:print('low digit pair',i,j,'row kernel',u,'column kernel',v,'polar',val)
    V=[0]*65536
    for t in range(512):
        V[(t>>5)*4096+L[t]]=1-2*quadratic(t)
    assert all(sum(x*x for x in V[4096*i:4096*(i+1)])==32 for i in range(16))
    return {'n':6,'real':[V]}

if __name__=='__main__':
    p=Path(__file__).parent/'submission'/'code.json'
    data=json.dumps(build(),separators=(',',':'))+'\n'
    if p.exists():
        assert p.read_text()==data
        print('Identical to existing tensor')
    else:
        p.parent.mkdir(exist_ok=True)
        p.write_text(data)
        print('Tensor written')
