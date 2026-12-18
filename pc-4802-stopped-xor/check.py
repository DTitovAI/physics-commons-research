"""Rational finite checks of the barriers. Only the Python standard library."""
from fractions import Fraction as Q
from itertools import product

def g_bounds(x, N=128):
    # Integrate the degree-N Taylor polynomial in v exactly.
    y=x-1
    assert y>0
    z=y*y
    # coefficients of exp(v+v^2/2) through v^N via c'=(1+v)c
    # omitted nonnegative terms have total bounded using radius 2y.
    c,d=Q(1),Q(1)
    power=y**3
    for i in range(N+1):
        z+=2*c*power/((i+1)*(i+2)*(i+3))
        c,d=d,(d+c)/(i+2)
        power*=y
    # At y the power tail <= 2^(-N-1) exp(2y+2y^2) < 2^(-N-1) 3^ceil(2y+2y^2)
    b=2*y+2*y*y
    return z,z+y**3*Q(3**(-(-b//1)),2**(N+1))/3

def rho_bounds(x,N=150):
    # rho''=2+x rho'
    t=Q(1)
    z=Q(0)
    for k in range(1,N+1):
        t*=x*x/(2*k-1)
        z+=t/k
    ratio=x*x/(2*N+1)
    assert 0<ratio<1
    return z,z+t/N*ratio/(1-ratio)

def enclose(n,a,b):
    m=2**n
    for fn,num in [(g_bounds,a),(rho_bounds,b)]:
        assert fn(Q(num,10**5))[1]<m<fn(Q(num+1,10**5))[0]
    lo=10**10//(a+1)
    hi=10**10//b+1
    print('n=%d: %d/100000 < bias < %d/100000'%(n,lo,hi))
    return Q(lo,100000),Q(hi,100000)

for n,a,b in [(3,282517,193958),(4,318670,228495),(8,429255,338784),(16,563095,483714)]:
    lo,hi=enclose(n,a,b)
    if n==16:
        assert lo>=Q(17758,100000) and hi<=Q(20674,100000)
    if n==4: assert lo>Q(31,100)>Q(1,4)

def sign(x,y):
    return 1-2*((x&y).bit_count()%2)

# Enumerate a stopped tree. Freeze all remaining increments on stopping.
# X uses the maximizing coordinate, not the entire terminal vector.
m=4
rows=[]
for signs in product((-1,1),repeat=7):
    v=[0]*m
    xs=[]
    for j,s in enumerate(signs):
        t=s if max(map(abs,v))<3 else 0
        v=[u+sign(i,j%m)*t for i,u in enumerate(v)]
        xs.append(t)
    k=max(range(m),key=lambda i:abs(v[i]))
    leaf=[v[i] if i==k else 0 for i in range(m)]
    rows.append((signs,xs,leaf))
def inner(row,j):
    return sum(a*sign(i,j%m) for i,a in enumerate(row[2]))
gain=cost=pair=0
for j in range(7):
    def project(L):
        avg={}
        for row in rows:
            key=row[0][:L]
            avg[key]=avg.get(key,0)+Q(inner(row,j),2**(7-L))
        return [avg[row[0][:L]] for row in rows]
    for row,u,v in zip(rows,project(j+1),project(j)):
        cost+=row[1][j]**2
        gain+=(u-v)**2
        pair+=row[1][j]*(u-v)
energy=sum(sum(x*x for x in row[2]) for row in rows)
assert pair==energy and pair**2<=cost*gain
print('Stopped Walsh tree: paths, energy, cost, primal gain (sums)',len(rows),energy,cost,gain)
print('PASS. No finite test establishes the stochastic or asymptotic theorems.')
