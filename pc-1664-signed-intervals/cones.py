"""Test cone geometry of the proposed signed-increment estimate.
Uses front states from collisions.py. Rebuild incremental optima
by explicit search over interval endpoints (no linear trade update)."""
from pathlib import Path
from runpy import run_path
from math import sqrt
from fractions import Fraction as Q
api=run_path(str(Path(__file__).with_name('collisions.py')))
state,data,END=api['state'],api['data'],api['END']
if not __debug__: raise SystemExit("assertions required")

def profiles(v):
    count=len(v)
    ans=[0.]*count
    for sign in (-1,1):
        prev=[0.]*count
        for k in range(1,count):
            row=[0.]
            for j in range(1,count):
                gain=max(prev[a]+sign*(v[j]-v[a]) for a in range(j))
                row.append(max(row[-1],gain))
            ans[k]=max(ans[k],row[-1])
            if row==prev:
                for l in range(k+1,count): ans[l]=max(ans[l],row[-1])
                break
            prev=row
    return ans

def window(p,q,t,center,radius):
    a,b=center-radius,center+radius
    xs={a,b}
    for T in [p,q]:
        xs.update(z.at(t) for z in T.snapshot(t) if a<z.at(t)<b)
    grid=sorted(xs)
    g=[[0.],[0.]]
    mass=0.
    for l,r in zip(grid,grid[1:]):
        if r-l<1.e-15: continue
        u=state(p.trace(t,(l+r)/2))
        v=state(q.trace(t,(l+r)/2))
        mass+=(r-l)*sum(abs(x-y) for x,y in zip(u,v))
        for k in (0,1):
            g[k].append(g[k][-1]+(r-l)*(v[k]-u[k]))
    pn=[max(x,y) for x,y in zip(*map(profiles,g))]
    norm=max(pn[n]/sqrt(n) for n in range(1,len(pn)))
    sup=max(abs(x) for y in g for x in y)
    return pn,norm,mass,sup

def test():
    # Independent exact counterexample to using a stationary window.
    # u=(0,e) on the left, (0,-e) on the right, comparison zero.
    # Flux (-x+x^2/2,y+y^2/2). The discontinuity travels at speed 1.
    for j in range(1,151):
        e=Q(1,10**j)
        start=Q(3,5)*e
        end=Q(4,5)*e
        assert end/start==Q(4,3) and end/e==Q(4,5)
    print("Exact Burgers control: fixed 4/3, enlarged base 4/5")
    fixed=proper=cost=0.
    tested=constraints=0
    for n in (2,5,9,13):
        for r in (.015,.0015,.00015):
            for close in (False,True):
                for narrow in (False,True):
                    p,q=data(n,r,3000+n+int(narrow),close,narrow)
                    aa=window(p,q,0.,0.,.6)[1]
                    bb=window(p,q,END,0.,.6)[1]
                    ref=api['slice_data'](p,q,0.)[2]
                    refb=api['slice_data'](p,q,END)[2]
                    assert abs(aa-ref)+abs(bb-refb)<1e-12*r
                    fixed=max(fixed,bb/aa)
                    for t in (.087,END):
                        for c,h in [(0.,.6),(0.,.17),(-.115,.052),(.115,.052),(.023,.013)]:
                            init,I,D,M=window(p,q,0.,c,h+2*t)
                            last,O,_,_=window(p,q,t,c,h)
                            if I<1e-20:
                                assert O<1e-15
                                continue
                            tested+=1
                            proper=max(proper,O/I)
                            for k in range(1,len(last)):
                                constraints+=1
                                cost=max(cost,(last[k]-init[min(k,len(init)-1)])/(r*(D+k*M)))
    print("Cones, finite interval counts",tested,constraints)
    print("Fixed window, shrinking cone: maximum P ratio",f"{fixed:.8g}",f"{proper:.8g}")
    print("Maximum positive part of (P_N top - P_N base) / (r (D+N M))",f"{cost:.8g}")
    print("These computed maxima apply only to the finite cases tested.")
if __name__=='__main__':test()
