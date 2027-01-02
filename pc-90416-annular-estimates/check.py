"""Exact polynomial and exponent checks. Python 3, no third-party packages."""
from fractions import Fraction as F
from random import Random

rng = Random(90416)

# Sparse polynomials in two variables over Z. Exponents are dictionary keys.
def add(*terms):
    c = {}
    for t in terms:
        for k, v in t.items():
            c[k] = c.get(k, 0) + v
    return {k:v for k, v in c.items() if v}

def scale(a, k):
    return {i:k*v for i, v in a.items() if k*v}

def sub(a, b):
    return add(a, scale(b, -1))

def m(a,b):
    c = {}
    for (i,j), v in a.items():
        for (s,t), w in b.items():
            k = (i+s,j+t)
            c[k] = c.get(k,0) + v*w
    return add(c)

def x(a):
    return {(i-1,j):i*v for (i,j),v in a.items() if i}

def y(a):
    return {(i,j-1):j*v for (i,j),v in a.items() if j}

def dot(u,v):
    return add(*(m(a,b) for a,b in zip(u,v)))

def J(a,b):
    return sub(m(x(a),y(b)),m(y(a),x(b)))

def poly():
    return add({(i,j):rng.randrange(-4,5) for i in range(4) for j in range(4-i)})

one = {(0,0):1}
for trial in range(36):
    surface = [poly() for _ in range(3)]
    vx,vy = [x(w) for w in surface],[y(w) for w in surface]
    g11,g12,g22 = sub(dot(vx,vx),one),dot(vx,vy),sub(dot(vy,vy),one)
    inc = sub(add(y(y(g11)),x(x(g22))),scale(x(y(g12)),2))
    assert not add(inc,scale(add(*(J(a,b) for a,b in zip(vx,vy))),2))
    # Projection onto first two axes. Orthogonal change of frame is immaterial.
    dif = [[sub(v,one) if i == j else v for i,v in enumerate(col)]
           for j,col in enumerate([vx,vy])]
    for i,j,g in [(0,0,g11),(0,1,g12),(1,1,g22)]:
        assert sub(g,dot(dif[i],dif[j])) == add(dif[i][j],dif[j][i])
    p = sub(vx[0], scale(one,2))
    q = add(vy[0],one)
    # Slice identity tested on chi(p)=p^4.
    p2 = m(p,p)
    cp,cpp = scale(m(p2,p),4),scale(p2,12)
    assert y(y(m(p2,p2))) == sub(x(m(cp,y(q))),m(cpp,J(p,q)))
    mean = rng.randrange(-4,5)
    linear = add(scale(one,4*mean**3),scale(sub(p,scale(one,mean)),12*mean**2))
    B = sub(cp,linear)
    assert m(cpp,J(p,q)) == add(J(B,q),scale(J(p,q),12*mean**2))
    # Product rule behind signed boundary integration, both slots.
    psi = poly()
    assert m(psi,J(B,q)) == sub(J(m(psi,B),q),m(B,J(psi,q)))
    assert m(psi,J(B,q)) == sub(J(B,m(psi,q)),m(q,J(B,psi)))
print("36 exact polynomial trials: incompatibility, projected metric, slice, Taylor and both boundary identities passed")

# Write M=L^u. At the proposed exponent the two powers must meet.
u = F(3,10)
bad_count = u + F(1,2)
relative_band_width = F(3,2)*u - F(1,2)
assert bad_count < 1 and relative_band_width < 0
# N ~ M and Delta ~ M^-1. Track the exponents in (10), (12), (16).
lower = ((1-F(8,5))*u - F(2,5)*u) / F(3,5)
outside = u/3 + F(2,3)*(2*u-F(3,2))
disks = F(2,3)*u + u-1
assert lower == outside == disks == -F(1,2)
assert F(4,3)>1  # summable distance tail after taking the 2/3 power
print("powers at M=L^(3/10): disk count", bad_count, "alpha/Delta",relative_band_width)
print("powers of L in the lower, outside and removed contributions:",lower,outside,disks)
# Worst exponential rates when s=exp(-v L).
for v in [F(1,4),F(1,3)]:
    assert -v+F(1,16)<0  # grown radii
    assert 2*v-1<0       # metric source
    assert max(-v,v-1)+v-F(1,32)<0  # cutoff derivative times L1 derivative of metric
print("endpoint exponential margins passed")
print("Finite checks only. The analytic estimates require proof review.")

# Intersection gives separation at most a+b. On the line of centers
# check the limiting distances and reject the old opposite weights.
cases=0
for a in range(1,18):
    for b in range(1,18):
        for j in range(12):
            distance=F(j*(a+b),11)
            center=b*distance/(a+b)
            assert center+a<=a+b and distance-center+b<=a+b
            cases+=1
assert F(10*11,11)+10==20>11
print("merged disk containment:",cases,"rational cases and one rejected old control")
