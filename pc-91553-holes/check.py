"""Finite floating-point diagnostics for the analytical argument. Python 3, standard library."""
from itertools import combinations
from cmath import exp,sqrt,pi
from math import floor
def pgrid(t):
    return [(1-z)/(1+z) for z in [sqrt(1-exp(2j*pi*i/t)) for i in range(t)]]
def coefficients(v):
    t=len(v)
    return [sum(z*exp(-2j*pi*i*d/t) for i,z in enumerate(v)).real/t for d in range(t)]
def compressed(v,a):
    return [[v[(j-i)%len(v)] for j in a] for i in a]
def root(v,a):
    mat=compressed(v,sorted(a))
    x=[1.]*len(mat)
    for _ in range(12000):
        y=[sum(w*u for w,u in zip(r,x)) for r in mat]
        ratios=[b/a for a,b in zip(x,y)]
        if max(ratios)-min(ratios)<5e-14:return sum(ratios)/len(x)
        norm=max(y)
        x=[u/norm for u in y]
    raise AssertionError("power iteration did not converge")
def solve_one(mat):
    n=len(mat)
    a=[r+[1.] for r in mat]
    for j in range(n):
        t=max(range(j,n),key=lambda i:abs(a[i][j]))
        a[j],a[t]=a[t],a[j]
        assert abs(a[j][j])>1e-10
        a[j]=[z/a[j][j] for z in a[j]]
        for i in range(n):
            if i!=j:a[i]=[x-a[i][j]*y for x,y in zip(a[i],a[j])]
    return [r[-1] for r in a]
def orbit(a,t):
    return {tuple(sorted((j+d)%t for j in a)) for d in range(t)}
def run(t,h):
    z=pgrid(t)
    v=coefficients(z)
    assert min(v)>0 and abs(sum(v)-1)<1e-12
    allsites=set(range(t))
    hb=tuple(i*t//h for i in range(h))
    label=orbit(hb,t)
    assert tuple(sorted(allsites-{j*t//(t-h) for j in range(t-h)})) in label
    val=root(v,allsites-set(hb))
    centered=coefficients([0]+[1/(val-r) for r in z[1:]])
    b=solve_one(compressed(centered,hb))
    assert min(b)>0 and abs(sum(b)-t*(1-val))<2e-10
    count=compared=0
    margin=1.
    for tail in combinations(range(1,t),h-1):
        j=(0,)+tail
        gap=[y-x for x,y in zip(j,j[1:]+(t,))]
        if t<=13:
            d=root(v,allsites-set(j))-val
            if j in label:assert abs(d)<1e-11
            else:
                assert d>1e-10
                margin=min(margin,d)
            count+=1
        if min(gap)*2*h>=t and max(gap)*h<=2*t:
            g=compressed(centered,j)
            d=sum(solve_one(g))-sum(b)
            assert d<5e-10
            if j not in label:assert d < -1e-10
            compared+=1
    print("T",t,"holes",h,"Perron cases",count,"common parameter",compared,
          "balanced root %.9f"%val,"min nonorbit delta","%.8g"%margin if count else "n/a")
for t,h in ((8,3),(11,4),(13,5),(36,4),(61,4)):run(t,h)
a={2,4,6,7}
b={0,1,4,6}
seq=sorted(a^b)
c=(a&b)|set(seq[::2])
d=(a&b)|set(seq[1::2])
v=coefficients(pgrid(8))
x,y,z,w=(root(v,i) for i in (a,b,c,d))
assert abs(x-y)<1e-12 and z<x<w
print("Control on two arbitrary equal-root sets and alternating split:",*(round(q,9) for q in (x,y,z,w)))
print("PASS. These tests do not give an explicit cutoff.")
