"""Exact illustrative certificates. The limit proof does not depend on them."""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import product

def shell(k):
    return [(i,j) for i,j in product(range(-4,5), repeat=2)
            if i*i+j*j-i*j==k]
coeff={1:352,3:25,4:9}
z={a:v for k,v in coeff.items() for a in shell(k)}
assert len(z)==18
D=2000
# The first shell sum of three cosines is >= -3/2. Each other cosine is >= -1.
rho=Q(3*352+6*(25+9),D)
energy=sum(Q((i*i-i*j+j*j)*w*w,D*D) for (i,j),w in z.items())
vertical=sum(Q(j*j*w*w,D*D) for (i,j),w in z.items())
assert 3*vertical==2*energy
p={(0,0):1}
mom=[Q(1)]
for k in range(1,21):
    nxt=defaultdict(int)
    for (i,j),a in p.items():
        for (x,y),b in z.items():
            nxt[i+x,j+y]+=a*b
    p=nxt
    mom.append(Q(p[0,0],D**k))
assert mom[1]==0 and mom[2]==sum(Q(w*w,D*D) for w in z.values())
v=mom[2]
penalty=v+sum(Q((-1)**k,k*(k-1))*v**k for k in range(2,11))
for n in [8,12,16,20]:
    poly=3*v+sum(Q(4*(-1)**(k+1),k*(k-1)*(k-2))*mom[k] for k in range(3,n+1))
    tail=4*rho**(n+1)/((n+1)*n*(n-1)*(1-rho))
    lower=poly-tail-penalty
    assert lower>0
    print("order",n,"quotient upper rounded up at 1e-8", -(-10**8*energy//lower))
print("energy",energy,"vertical",vertical,"variance",v,"negative excursion <=",rho)
print("entropy lower",lower)
assert lower>Q(3991,10000)
assert energy<Q(474,1000)*Q(3991,10000)
assert energy*1000<474*lower
assert 2*(energy+Q(2,25)*vertical)<lower
print("strict below half gap up to h=83/100, certified")

# Independent finite analogue of deleting a segment from the box average.
from collections import Counter
m=3
V=((1,0),(1,0),(0,1),(0,1),(1,-2))
def shift(x,v,k,N):
    return tuple((a+k*b)%N for a,b in zip(x,v))
def val(x):
    return 3*x[0]**2+x[1]+x[0]*x[1]
def conditional(dropped):
    counts=Counter()
    values=Counter()
    for x in product(range(m), repeat=2):
        for bits in product(range(2),repeat=len(V)):
            y=tuple(2*a for a in x)
            for i,(b,v) in enumerate(zip(bits,V)):
                if i!=dropped:
                    y=shift(y,v,b,2*m)
            counts[y]+=1
            values[y]+=val(x)
    assert len(counts)==(2*m)**2 and len(set(counts.values()))==1
    return {y:Q(values[y],counts[y]) for y in counts}
f=conditional(None)
for j,direction in enumerate(V):
    g=conditional(j)
    energy=0
    for y in f:
        hi,lo=(shift(y,direction,i,2*m) for i in (1,-1))
        assert 2*(f[hi]-f[y])==g[hi]-g[lo]
        energy+=(2*m*(f[hi]-f[y]))**2
    original=sum((m*(val(shift(x,direction,1,m))-val(x)))**2
                 for x in product(range(m),repeat=2))
    assert energy <= 4*original
print("five segment-deletion identities on all 36 points and energy bounds passed")
