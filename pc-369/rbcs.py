"""Reanalyse the six original RbCs points with exact interval feasibility (standard library)."""
import csv
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path

from return_bounds import fit_atoms


def data():
    path=Path(__file__).with_name('Fig3b.csv')
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='dedf913e3f6c5af1be87f12971df61313a7abaa01d46cc3abac68f036abcab8a'
    with path.open(newline='') as stream:
        row=csv.reader(stream);next(row)
        return sorted((F(750,int(f)),F(a),F(s)) for f,a,s in row)


def hull(points):
    out=[]
    for x,y in points:
        while len(out)>1:
            a,b=out[-2];c,d=out[-1]
            if (d-b)*(x-c)<(y-d)*(c-a): break
            out.pop()
        out.append((x,y))
    return out


def check_box(samples,k,cap=F(1),dead_time=F(0)):
    # H here is the scaled integrated return distribution, G in README.md.
    def scaled(x,a):
        a=max(a,F(0));return x*a/(1+a)/F(3,4)
    xs=[x for x,_,_ in samples]; assert 0<=dead_time<xs[0] and 0<=cap<=1
    bounds=[(scaled(x,a-k*s),scaled(x,a+k*s)) for x,a,s in samples]
    points=[(F(0),F(0))]
    if dead_time:points.append((dead_time,F(0)))
    nodes=hull(points+[(x,u) for x,(_,u) in zip(xs,bounds)])
    slopes=[min(cap,(d-b)/(c-a)) for (a,b),(c,d) in zip(nodes,nodes[1:])]
    def curve(x):
        return sum(m*max(0,min(x,c)-a) for ((a,_),(c,_)),m in zip(zip(nodes,nodes[1:]),slopes))
    fitted=[curve(x) for x in xs]
    return all(l<=v<=u for v,(l,u) in zip(fitted,bounds)),fitted,slopes[-1]


def bracket(predicate,steps=26):
    low,high=F(0),F(1);assert not predicate(low) and predicate(high)
    for _ in range(steps):
        mid=(low+high)/2
        if predicate(mid):high=mid
        else:low=mid
    return low,high


def check():
    samples=data();xs=[x for x,_,_ in samples]; ys=[(x*a/(1+a)/F(3,4)) for x,a,_ in samples]
    x0,y0=[0]+xs,[0]+ys
    slopes=[(b-a)/(v-u) for a,b,u,v in zip(y0,y0[1:],x0,x0[1:])]
    # Necessary tests allow an atom at zero. The constructive upper brackets
    # impose a 1 microsecond minimum delay and give admissible positive atoms.
    eps=F(1,1000)
    k_lo,_=bracket(lambda k:check_box(samples,k)[0]);_,k_hi=bracket(lambda k:check_box(samples,k,dead_time=eps)[0]);
    c_lo,_=bracket(lambda c:check_box(samples,F(1),c)[0]);_,c_hi=bracket(lambda c:check_box(samples,F(1),c,eps)[0]);
    ok,fit,last=check_box(samples,F(1),c_hi,eps);assert ok
    atoms=fit_atoms(xs,fit,last);assert last<=c_hi
    ok2,edge,edge_last=check_box(samples,k_hi,dead_time=eps);assert ok2
    fit_atoms(xs,edge,edge_last)
    # Independently construct predictions and take them back to the measured ratio.
    real=[]
    for (x,a,s),g in zip(samples,fit):
        y=F(3,4)*g/x
        pred=y/(1-y);assert abs(pred-a)<=s
        real.append(float(pred))
    # Common exposure alpha=4/5 corresponds to the finite reference loss product 4.
    # A second physical law moves the permanent mass to a return beyond the final gate.
    alpha=F(4,5);physical=[(t,m/alpha) for t,m in atoms];permanent=1-sum(m for _,m in physical)
    delayed_all=physical+[(xs[-1]+1,permanent)];assert 0<permanent<1
    for x,g in zip(xs,fit):
        for law in (physical,delayed_all):
            assert alpha*sum(m*max(0,x-t) for t,m in law)==g
    return dict(dataset='Gregory et al., Fig3b.csv; DOI 10.15128/r2j9602061h',
                dark_times_ms=list(map(float,xs)), central_secants=list(map(float,slopes)),
                minimum_error_multiplier_bracket=[float(k_lo),float(k_hi)],
                one_SEM_minimum_scaled_delayed_mass_bracket=[float(c_lo),float(c_hi)],
                one_SEM_upper_unresolved_permanent_fraction_at_most=float(1-c_lo),
                one_SEM_explicit_scaled_distribution=[[str(t),str(m)] for t,m in atoms],
                one_SEM_witness_predicted_fractional_number_excess=real,
                paired_witness_exposure=str(alpha),paired_witness_permanent_fractions=[0,float(permanent)],
                paired_witness_extra_return_ms=str(xs[-1]+1),
                conditioning='saturated light, uniform encounter phase, common two-body exposure and common unresolved return distribution; marginal SEM boxes are not confidence regions')


if __name__=='__main__':print(json.dumps(check(),indent=2))
