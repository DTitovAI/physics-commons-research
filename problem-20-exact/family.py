"""A uniform minimizer classification for per - k*|q|^2/8, for 0 < k <= 1."""
import json
from collections import Counter
from fractions import Fraction as Q
import verify as g

OUTER = ((Q(65,100),Q(77,100)),(Q(28,100),Q(44,100)),
         (Q(-44,100),Q(-28,100)),(Q(-77,100),Q(-65,100)))
PARTS = 8


def reference(k):
    # Coarse rational control points only. Correctness is certified by the box cover.
    t = Q(round((72654-3900*k+312*k*k)/10),10000)
    s = Q(round((32492+10250*k-3694*k*k)/10),10000)
    return t, s, -s, -t


def controls(v0, v1, k, witness, norms):
    a,b = k.numerator,k.denominator
    u,d = witness.numerator,witness.denominator
    return g.bernstein([(b*x+a*(y-x))*d-b*u*n for x,y,n in zip(v0,v1,norms)])


def inverse_orders(center):
    groups = {chart: [] for chart in g.CHARTS}
    for a in (1,2,3,4):
        for b in range(5):
            order = [(a*i+b)%5 for i in range(5)]
            chart,_ = g.transport(g.REF,[(t,t) for t in center],order)
            groups[chart].append([order.index(i) for i in range(5)])
    return groups


def lands_in_reference(chart, integer_box, unit, orders):
    box = [(Q(l,unit),Q(r,unit)) for l,r in integer_box]
    for order in orders:
        try:
            _, back = g.transport(chart,box,order,g.REF)
        except ZeroDivisionError:
            continue
        if all(l < x <= y < r for (x,y),(l,r) in zip(back,OUTER)):
            return True
    return False


def cover(chart, endpoints, moment, orders):
    # Each coordinate is cut at most fifteen times. Use an exact fixed-unit grid.
    units = 1 << 16
    stack = [((*endpoints,moment),((-units,units),)*4,0)]
    stats = Counter()
    deepest = 0
    while stack:
        net, box, depth = stack.pop()
        deepest = max(deepest, depth)
        if min(net[2]) > 0:
            stats["moment"] += 1
        elif min(net[0]) > 0 and min(net[1]) > 0:
            stats["both_endpoints"] += 1
        elif depth>=24 and depth%4==0 and lands_in_reference(chart,box,units,orders):
            stats["direct_symmetry"] += 1
        else:
            if depth>=60:
                raise ValueError(("unresolved family box",chart,box))
            axis = depth % 4
            lo,hi = box[axis]
            assert (lo+hi)%2==0
            mid = (lo+hi)//2
            halves = [g.halves(v,axis) for v in net]
            for side,interval in enumerate(((lo,mid),(mid,hi))):
                child = box[:axis]+(interval,)+box[axis+1:]
                stack.append((tuple(v[side] for v in halves),child,depth+1))
    return stats, deepest


def uniform():
    per = [(1,p) for p in g.PERMS]
    f20 = [(1-g.character("F20_2",p),p) for p in g.PERMS if g.character("F20_2",p)!=1]
    norms = [g.denominator(x) for x in g.GRID]
    grids = {}
    for chart in g.CHARTS:
        v0 = [g.direct(per,chart,t) for t in g.GRID]
        v1 = [g.direct(f20,chart,t) for t in g.GRID]
        moment = g.bernstein([20*d-8*(x-y) for x,y,d in zip(v0,v1,norms)])
        if chart==g.REF:
            for v in (v0,v1):
                g.check_convex(v,OUTER,Q(1,4))
        grids[chart] = (v0,v1,moment)
    totals = Counter()
    details = []
    maximum = 0
    for i in range(PARTS):
        ends = (Q(i,PARTS),Q(i+1,PARTS))
        center = reference(sum(ends)/2)
        orders = inverse_orders(center)
        a,b = [g.direct(w,g.REF,center)/g.denominator(center) for w in (per,f20)]
        stats = Counter()
        deepest = 0
        for chart,(v0,v1,moment) in grids.items():
            endpoints = [controls(v0,v1,k,a+k*(b-a),norms) for k in ends]
            chunk,depth = cover(chart,endpoints,moment,orders[chart])
            stats.update(chunk)
            deepest = max(deepest,depth)
        maximum = max(maximum,deepest)
        totals.update(stats)
        details.append({"from":str(ends[0]),"to":str(ends[1]),"depth":deepest,**stats})
    return {"interval":"(0,1]","parts":PARTS,"charts_per_part":16,"maximum_depth":maximum,
            "totals":dict(totals),"canonical_hessian_lower":"1/4","slices":details}


if __name__=="__main__":
    print(json.dumps(uniform(),sort_keys=True))
