"""Exact finite observations for arbitrary delayed returns in a saturated chopped trap."""
import json
from fractions import Fraction as F
from itertools import product


def hinges(atoms,x):
    return sum(m*max(x-t,0) for t,m in atoms)


def fit_atoms(xs,hs,q):
    """Return a positive-delay distribution of prescribed total mass, or raise."""
    if len(xs)!=len(hs) or len(xs)<2 or not 0<xs[0] or not 0<=q<=1:
        raise ValueError('need at least two positive ordered times and a mass in [0,1]')
    ts = [F(0),*map(F,xs)]
    vs = [F(0),*map(F,hs)]
    if any(a>=b for a,b in zip(ts,ts[1:])):
        raise ValueError('dark windows must increase')
    slopes=[(b-a)/(v-u) for a,b,u,v in zip(vs,vs[1:],ts,ts[1:])]
    if slopes[0]<0 or slopes[-1]>q or any(a>b for a,b in zip(slopes,slopes[1:])):
        raise ValueError('incompatible slopes or delayed mass')
    if slopes[0] and slopes[0]==slopes[1]:
        raise ValueError('a positive first slope cannot already be a plateau')
    # Realise every secant with a step CDF. All atoms are at strictly positive times.
    atoms=[]
    level=slopes[0]
    if level:
        level=(slopes[0]+slopes[1])/2
        atoms.append((ts[1]*(1-slopes[0]/level),level))
    for t,s in zip(ts[1:],slopes[1:]+[F(q)]):
        if s>level:
            atoms.append((t,s-level))
        level=s
    assert sum(m for _,m in atoms)==q and all(hinges(atoms,x)==v for x,v in zip(xs,hs))
    return atoms


def phase_integral(gaps,bright,t):
    """Independent continuous phase test by partition at every pulse/return boundary."""
    period=sum(gaps)+len(gaps)*bright
    intervals=[]; p=0
    for gap in gaps:
        intervals.append((p,p+gap));p+=gap+bright
    breaks={F(0),period}
    for a,b in intervals:
        breaks.update((a,b,(a-t)%period,(b-t)%period))
    edges=sorted(breaks);total=F(0)
    for a,b in zip(edges,edges[1:]):
        u=(a+b)/2
        if any(l<=u and u+t<=r for l,r in intervals):total+=b-a
    return total/period


def check():
    cases=0;moments=0;splits=0
    times=[F(1,4),F(1),F(3),F(5)];grid=[F(1,2),F(1),F(2),F(4)]
    for ns in product(range(4),repeat=4):
        if sum(ns)>8:continue
        law=[(t,F(n,8)) for t,n in zip(times,ns) if n];hs=[hinges(law,x) for x in grid]
        lower=(hs[-1]-hs[-2])/(grid[-1]-grid[-2]);cases+=1
        for q in [lower,(1+lower)/2,F(1)]:
            atoms=fit_atoms(grid,hs,q)
            assert sum(t*m for t,m in atoms)==grid[-1]*q-hs[-1];moments+=1
    for a,b,t in product([F(1,5),F(2),F(7,2)],repeat=3):
        law=[(t,F(1))];period=a+b+F(2,3)
        split=sum(hinges(law,x) for x in (a,b))/period
        assert split==phase_integral([a,b],F(1,3),t)
        assert hinges(law,a+b)/period==phase_integral([a+b],F(2,3),t)
        assert (hinges(law,a+b)-hinges(law,a)-hinges(law,b))==min(t,a,b,max(0,a+b-t));splits+=1
    xs=[F(1),F(2),F(4)];hs=[F(1,8),F(1,2),F(3,2)];q0=F(1,2);q1=F(1);a=F(0)
    examples=[fit_atoms(xs,hs,q) for q in [q0,q1]]
    return dict(atomic_laws=cases,exact_attainments=moments,window_splits=splits,
                example_dark_times=list(map(str,xs)),example_hinges=list(map(str,hs)),
                example_permanent_fractions=[str(1-a-q) for q in (q0,q1)],
                witness_laws=[[[str(t),str(m)] for t,m in law] for law in examples],
                example_conditional_mean_upper='2',example_permanent_interval_with_mean_bound=['1/4','1/2'])


if __name__=='__main__':print(json.dumps(check(),indent=2))
