import sys,time,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'sat'))
from pysat.solvers import Solver
from base import *
def sat(n,c,kind='cadical195',phase=0):
    l,r=face(c)
    L,R=labels(n,l),labels(n,r)
    M=1<<len(l);b=len(r)
    ts=time.time()
    with Solver(name=kind) as s:
        add=s.add_clause
        for a,z in zip(L,R):
            for j in range(b):add([(a*b+j+1)*(1 if z>>j&1 else -1)])
        free=M*b
        for d in range(len(l)):
            for a in range(M):
                if a>>d&1: continue
                x=a*b+1;y=(a+(1<<d))*b+1
                # choose a single permitted bit to differ, binary selector
                t=(b-1).bit_length()
                for j in range(b):
                    for h in range(t):
                        k=(free+1+h)*(1 if j>>h&1 else -1)
                        add([x+j,-y-j,k])
                        add([-x-j,y+j,k])
                free+=t
        if phase:s.set_phases([(x*b+j+1)*(1 if phase>>j&1 else -1) for x in range(M) for j in range(b)])
        print('built',n,M,round(time.time()-ts,2),flush=True)
        ok=s.solve()
        print(ok,round(time.time()-ts,2),s.accum_stats(),flush=True)
        if not ok:return None
        y=s.get_model()
        f=[sum((y[x*b+j]>0)<<j for j in range(b)) for x in range(M)]
        assert all(f[x]==v for x,v in zip(L,R))
        assert all((f[x]^f[x^(1<<j)]).bit_count()<=1 for x in range(M) for j in range(len(l)))
        return f
if __name__=='__main__':
 for n in (6,8,10,12,14):
    resp=sat(n,family(n))
    if not resp:break
    Path('work/f%d.json'%n).write_text(json.dumps(resp))
