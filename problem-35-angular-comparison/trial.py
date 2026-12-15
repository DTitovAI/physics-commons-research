"""Independent polygonal control for the strict threshold in Section 9."""
from pathlib import Path
import sys,json

def build(n=256):
    scale=2**38
    Q=n**3
    half=[j**3 for j in range(n)]
    knots=half+[Q]+[2*Q-j for j in reversed(half)]
    def radius(j):
        if j==2*Q:
            return 1
        lo,hi=0,scale
        while hi-lo>1:
            x=(lo+hi)//2
            if 2*Q*(scale-x)**28*(scale**2+28*x*scale+406*x*x)>=(2*Q-j)*scale**30:
                lo=x
            else:
                hi=x
        return lo/scale
    R=list(map(radius,knots))
    if not all(a<b for a,b in zip(R,R[1:])):
        raise ValueError("non-increasing radius")
    return dict(N=2,Q=Q,T=knots,R=R,U=[0,Q],start=[[0,2*Q]],speed=[[1,-1]],dirs=[[[1,0,0],[-1,0,0]]])
if __name__=='__main__':
    out=Path(sys.argv[1])
    out.mkdir(exist_ok=True)
    with (out/'N2.json').open('x') as f:
        f.write(json.dumps(build(),separators=(',',':'))+'\n')
