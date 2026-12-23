"""Exact rational checks on barrier signs, averages and an empty-cube prefix."""
from fractions import Fraction as F
from itertools import product

assert __debug__
directions=((0,1),(0,-1),(1,0),(-1,0))
def nb(x):
    return [(x[0]+i,x[1]+j) for i,j in directions]

def apply(f,x):
    return f.get(x,0)-sum((f.get(y,0) for y in nb(x)),F(0))/4

def solve(cells,rhs):
    N=len(cells)
    mat=[[F(int(x==y))-F(int(x in nb(y)),4) for y in cells]+[rhs[x]] for x in cells]
    for i in range(N):
        a=mat[i][i]
        assert a
        v=mat[i]=[b/a for b in mat[i]]
        for j in range(N):
            if j==i: continue
            b=mat[j][i]
            if b:mat[j]=[s-b*z for s,z in zip(mat[j],v)]
    return {x:r[-1] for x,r in zip(cells,mat)}

def average(f,x):
    return sum((f[x[0]+i,x[1]+j] for i,j in product((-1,0,1),repeat=2)),F(0))/9

cells=list(product(range(-3,4),repeat=2))
centers=list(product(range(-2,3),repeat=2))
interior=list(product(range(-1,2),repeat=2))
source={x:F(int(x==(0,0))) for x in cells}
cloud={x:F(2,3)*int(x[0]**2+x[1]**2<=4) for x in cells}
bits={x:F(int((x[0]+2*x[1])%3!=0)) for x in cells}
u=solve(cells,source)
s=solve(cells,bits)
w=solve(cells,cloud)
z={x:w[x]-s[x] for x in cells}
assert all(apply(u,x)==source[x] for x in cells)
assert all(apply(z,x)==cloud[x]-bits[x] for x in cells)
for n in (1,23,10**6):
    assert all((n*u[x]-s[x])-(n*u[x]-w[x])==z[x] for x in cells)
avg={x:average(z,x) for x in centers}
test={x:cloud[x]-bits[x] for x in cells}
for x in interior:assert apply(avg,x)==average(test,x)
assert not any(avg[x]==max(avg.values()) and average(test,x)<0 for x in interior)
assert not any(avg[x]==min(avg.values()) and average(test,x)>0 for x in interior)
print("matched-source and moving-average identities",len(cells),"sites,",len(interior),"interior centers")
# Exact extrema check includes ties.
extrema=0
for values in product(range(-1,2),repeat=5):
    lap=F(4*values[0]-sum(values[1:]),4)
    if values[0]==max(values):
        assert lap>=0
        extrema+=1
    if values[0]==min(values):
        assert lap<=0
        extrema+=1
print("extremum sign checks including ties",extrema)

# Dimensionless profile, divided by t*r_t^2. For d>2 use its rational formula.
rad=0
for d in range(3,22):
    for j in range(1,101):
        x=F(j,100)
        y=F(2,d-2)*(x**(2-d)-1)-(1-x*x)
        assert y>=(1-x)**2
        if j==100:assert y==0
        rad+=1
print("radial lower bounds",rad)
# At d=2 the derivative polynomial after multiplying by z is 2*(z^2-1).
for j in range(1,101):
    z0=F(j,100)
    assert 2*(1-z0*z0)>=2*z0*(1-z0)

# Poisson prefix in an empty square. Check the predicted stop intensity including corners.
for L in (24,37,60):
    h=L//6
    alpha=F(1,1000)
    box=list(product(range(L),repeat=2))
    def dist(x):return min(x[0],x[1],L-1-x[0],L-1-x[1])
    g={x:alpha*sum(max(h-i,0)**2 for i in (x[0],x[1],L-1-x[0],L-1-x[1])) for x in box}
    Ag={x:apply(g,x) for x in box}
    B={x:Ag[x] if not dist(x) else 0 for x in box}
    stop={x:B[x]-Ag[x] for x in box}
    assert all(0<=stop[x]<=alpha for x in box)
    assert min(B[x] for x in box if dist(x)==0)>0
    assert all(stop[x]==g[x]==0 for x in box if dist(x)>h)
    assert all(g[x]+stop[x]==B[x]+sum((g.get(y,0) for y in nb(x)),F(0))/4 for x in box)
    assert any(-Ag[x]<0 for x in box)
    print("prefix",L,"sites",L**2,"total stops",sum(stop.values()),"peak",max(stop.values()))
for d in range(2,101):
    assert F(3,4)*(d-F(1,4))>F(5,4)
    assert F(1,3*d+6)>0
print("finite checks passed")
