"""Exact bounds for the six-site seed. No external data or packages."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt

assert __debug__
e = Q(1,10**10)
sites = [(7,0),(-7,0),(17,0),(-17,0),(0,1),(0,-1)]
# Actual coordinates are (x/10,y sqrt(51)/10,0).
v = [Q(x,10000) for x in [-21665,-21665,-14109,-14109,-19934,-19934]]

def enclosure(i,j):
    a,b = sites[i]
    c,d = sites[j]
    L = (a-c)**2 + 51*(b-d)**2
    assert L >= 100
    t = isqrt(100*10**20//L)
    lo,hi = e*t,e*(t+1)
    assert L*lo*lo <= 100 < L*hi*hi
    return lo,hi

C = []
count = 0
for size in range(7):
    rows = []
    for subset in combinations(range(6),size):
        count += 1
        pairs = [enclosure(i,j) for i,j in combinations(subset,2)]
        rows.append(tuple(sum((v[i] for i in subset),Q(0))+sum(p[s] for p in pairs) for s in (0,1)))
    C.append(tuple(min(r[k] for r in rows) for k in (0,1)))
    print('C',size,*(str(val) for val in C[-1]))
assert count == 64
def half_diff(z,i,j):
    return ((z[i][0]-z[j][1])/2,(z[i][1]-z[j][0])/2)
dl,dh = half_diff(C,2,4)
assert Q(13,1000) < dl <= dh < Q(14,1000)
print('scaled crossing shift',dl,dh)
for j in (0,1,3,5,6):
    gap = C[j][0]-C[2][1]+(j-2)*(dl if j>2 else dh)
    assert gap > Q(18,1000)
    print('site gap lower bound at',j,gap)
assert C[3][1]-C[2][0]+dh < Q(1,40)
# A remote escaped electron costs one chemical step.
D = [(min(l-i for i,(l,h) in enumerate(C[:j+1])),
      min(h-i for i,(l,h) in enumerate(C[:j+1]))) for j in range(9)]
assert all(D[j]==(C[j][0]-j,C[j][1]-j) for j in (2,3,4))
assert D[2][0]>D[3][1]>D[4][1]
assert D[3][0]-(D[2][1]+D[4][1])/2>Q(18,1000)
print('64 configurations checked, strict middle gap with strict binding')

# Independently convolve the nominal shifted site costs with a core
# whose N=0 and N=1 grand energies are separated by a very small gap.
def conv(x,y):
    return [min(x[k]+y[j-k] for k in range(max(j-len(y)+1,0),min(j+1,len(x)))) for j in range(len(x)+len(y)-1)]
ds = Q(dl+dh,2)
grand = [(l+h)/2+j*ds for j,(l,h) in enumerate(C)]
assert grand[2]==grand[4]<grand[3]
for m in range(1,13):
    y = [Q(0)]
    for i in range(m):
        y = conv(y,grand)
    for cost in (Q(1,10000000),Q(1,5)):
        r = conv(y,[cost,Q(0)])
        base = 1+2*m
        for i in range(1,2*m):
            j = base+i
            assert 2*r[j]-r[j-1]-r[j+1] == 2*(-1)**(i+1)*min(cost,grand[3]-grand[2])
    tie = conv(y,[Q(0),Q(0)])
    assert len(set(tie[2*m:4*m+2]))==1
print('1..12 replicas checked at two core gaps, and exact tie destroys alternation')

# Cross-check the site bounds by 27 multiplicities rather than 64 subsets.
# The minimum interaction of two singleton horizontal pairs is 5/12.
from itertools import product
assert Q(7001400,10**7)**2 < Q(25,51) < Q(7001401,10**7)**2
assert Q(5423261,10**7)**2 < Q(5,17) < Q(5423262,10**7)**2
cells=[[] for _ in range(7)]
for a,b,c in product(range(3),repeat=3):
    E=a*v[0]+b*v[2]+c*v[4]+Q(5,7)*(a==2)+Q(5,17)*(b==2)+a*c
    E+=Q(5,12) if a==b==1 else Q(17,24)*a*b
    cells[a+b+c].append(tuple(E+Q(7001400+i,10**7)*(c==2)+Q(5423261+i,10**7)*b*c for i in (0,1)))
bounds=[(0,0),(-21665,-21665),(-36188,-36187),(-36130,-36129),
        (-36451,-36450),(-23950,-23948),(-4305,-4303)]
for s,rows in enumerate(cells):
    l,h=(min(row[i] for row in rows) for i in (0,1))
    assert Q(bounds[s][0],10000)<=min(C[s][0],l)<=max(C[s][1],h)<=Q(bounds[s][1],10000)
    assert max(C[s][0],l)<=min(C[s][1],h)
print('independent multiplicity calculation and all printed enclosures OK')

# Verify the order of minimax on a finite two-site example.
# Opposite slopes at two trial densities permit a single robust mixture.
# After normalizing mass, the two contrasts are +/-(1,-1).
# For gap r in the sup norm, an adversary chooses a difference in [-2r,2r].
# The two affine values are d0+x, d1-x. Their lower envelope peaks at
# the clipped crossing. Mixing first yields the same value at 0, 1/2 or 1.
tested=0
for d0,d1,r in product(range(-4,5),range(-4,5),range(5)):
    h=2*r
    x=min(h,max(-h,Q(d1-d0,2)))
    lower=min(d0+x,d1-x)
    upper=min(a*d0+(1-a)*d1+h*abs(2*a-1) for a in [0,Q(1,2),1])
    assert lower==upper
    tested+=1
assert min(0+2,0+2)>0 and Q(1,2)*0+Q(1,2)*0+2*abs(2*Q(1,2)-1)==0
print('two-site minimax tests',tested,'including the need for mixtures')

