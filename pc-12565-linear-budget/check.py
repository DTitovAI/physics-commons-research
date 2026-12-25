"""Finite exact checks of the two stopped Green tests. Standard library."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
assert __debug__
def test(d,r,n):
    x=(0,)*d
    box=list(product(range(-r,r+1),repeat=d))
    def step(y,i,s):
        return y[:i]+(y[i]+s,)+y[i+1:]
    def near(y):
        return [step(y,i,s) for i in range(d) for s in (-1,1)]
    rim=sorted({z for y in box for z in near(y)}-set(box))
    def P(f,y):
        return sum(f.get(z,0) for z in near(y))*F(1,2*d)
    def A(f,y):
        return f.get(y,0)-P(f,y)
    v={y:F(int(y==x)) for y in box}
    g=defaultdict(F)
    h=defaultdict(F)
    for j in range(n):
        for y in box:
            g[y]+=v[y]
            h[y]+=(n-j-1)*v[y]
        v={y:(v[y]+P(v,y))/2 for y in box}
    T=sum(g.values())
    assert T>=F(n,2)
    for y in box:
        assert A(g,y)==2*(int(y==x)-v[y])
        assert A(h,y)==2*(n*int(y==x)-g[y])
    assert sum(-A(g,y) for y in rim)==2*(1-sum(v.values()))
    assert sum(-A(h,y) for y in rim)==2*(n-T)
    # Coefficients of deficits outside and at the terminal step.
    for y in box+rim:
        assert (v[y] if y in box else -A(g,y)/2)>=0
        assert (0 if y in box else -A(h,y)/2)>=0
    # Actual conservative moves, with multiple occupancy.
    u=defaultdict(int)
    b={y:4*d+5 for y in box+rim}
    z=dict(b)
    M=[F(0),F(0)]
    for i,y in enumerate(box+rim):
        for j in range((3*i+1)%(2*d+5)):
            w=near(y)[(i*i+3*j)%(2*d)]
            for k,f in enumerate((g,h)):
                M[k]+=f.get(w,0)-P(f,y)
            u[y]+=1
            z[y]-=1
            z[w]=z.get(w,0)+1
    for k,f in enumerate((g,h)):
        assert sum(f[y]*(z[y]-b[y]) for y in box)==M[k]-sum(u[y]*A(f,y) for y in box+rim)
    return len(box)+len(rim)
tot=0
for d,lim in [(1,8),(2,5),(3,3)]:
    for r in range(1,lim+1):
        tot+=test(d,r,r*r)
print('Exact lazy-kernel tests: 16 cubes, dimensions 1 to 3')
print('Interior and exterior coefficient pairs:',tot)
print('Both balances, rim signs and surviving mass bounds passed.')
