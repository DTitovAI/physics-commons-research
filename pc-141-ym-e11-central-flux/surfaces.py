"""Exact small surface enumerations mod 3, plus floating point face checks."""
from itertools import combinations,product
from collections import Counter
import math,cmath,json
from fractions import Fraction

# One cube with six independent marks before conditioning. Reverse the negative
# faces. At identity links the relative factor is exactly 1+2 eta^6.
def one_cube(v):
    # relative weights (v,1,1), v = exp(3 beta / 2)
    eta=Fraction(v-1,v+2)
    flat=sum(v**z.count(0) for z in product(range(3),repeat=6) if sum(z)%3==0)
    assert Fraction(3*flat,(v+2)**6)==1+2*eta**6
    return str(1+2*eta**6)

def boundary(face):
    x,axes=face
    for j,i in enumerate(axes):
        y=list(x)
        y[i]=(y[i]+1)%4
        e=axes[:j]+axes[j+1:]
        yield (x,e),-(-1)**j
        yield (tuple(y),e),(-1)**j

def poly(faces,require_periods):
    # Incidence at every edge plus tests against the six wrapping twist seams.
    m=len(faces)
    rows={}
    for col,p in enumerate(faces):
        for row,k in boundary(p):rows.setdefault(row,[0]*m)[col]=k%3
        x,axes=p
        if require_periods and all(x[i]==0 for i in axes):
            rows.setdefault(('flux',axes),[0]*m)[col]=1
    a=list(rows.values())
    piv=[]
    for col in range(m):
        r=len(piv)
        p=next((i for i in range(r,len(a))if a[i][col]),None)
        if p is None:continue
        a[r],a[p]=a[p],a[r]
        a[r]=[(x*a[r][col])%3 for x in a[r]]
        for i,row in enumerate(a):
            if i!=r and row[col]:
                a[i]=[(x-y*row[col])%3 for x,y in zip(row,a[r])]
        piv.append(col)
    free=[j for j in range(m) if j not in piv]
    counts=Counter()
    for assignment in product(range(3),repeat=len(free)):
        u=[0]*m
        for j,e in zip(free,assignment):u[j]=e
        for i,j in enumerate(piv):
            u[j]=(-sum(a[i][l]*u[l] for l in free))%3
        counts[sum(v!=0 for v in u)]+=1
    return dict(sorted(counts.items()))

axes=range(4)
shell=[(x,p)for p in combinations(axes,2)for x in product(range(2),repeat=4)
       if all(x[i]==0 for i in p)]
h=poly(shell,True)
assert len(shell)==24 and sum(h.values())==3**7 and h[0]==1 and h[6]==16
assert all(k==0 or k>=6 for k in h)
wrap=[((i,j,k,1),(0,1))for i,j,k in product(range(4),range(4),range(2))]
assert poly(wrap,False)=={0:1,16:4,32:4}
assert poly(wrap,True)=={0:1,32:2}

z=cmath.exp(2j*math.pi/3)
count=0
for i,j in product(range(30),repeat=2):
    u=sum(cmath.exp(2j*math.pi*a/30) for a in (i,j,-i-j))/3
    for beta in [0,.005,.05,.2,.7,1,3,6,15]:
        w=[math.exp(beta*(u*z**k).real)for k in range(3)]
        a=sum(w[k]*z**(-k)for k in range(3))/sum(w)
        eta=math.expm1(1.5*beta)/(math.exp(1.5*beta)+2)
        assert abs(a)<=eta+4e-15
        if i==j==0:assert abs(a-eta)<5e-15
        for k in range(3):assert abs(3*w[k]/sum(w)-1-2*(a*z**k).real)<8e-15
        count+=1
# Four orientations per site, two signs per cube, eta = beta/2 + O(beta^2).
lead=Fraction(math.comb(4,3)*2,2**6)
assert lead==Fraction(1,8)
# At x=1/V the elementary union bounds enclose exp(-12) asymptotically.
# Only a limit check of the two closed formulae, no sampled large lattice.
err=[]
for n in [8,32,128,512]:
    V=n**4
    low=math.exp(-6*V*math.log1p(2/V))
    up=low+60*V*(2/(V+2))**2
    assert math.exp(-12)<low<up
    err.append(up-math.exp(-12))
assert all(e>f for e,f in zip(err,err[1:])) and err[-1]<4e-9
print(json.dumps(dict(crossover_envelopes=len(err),single_cube=[one_cube(x)for x in (1,2,4,17)],
    hypercube=h,wrap_without_flux=poly(wrap,False),wrap_with_flux=poly(wrap,True),
    character_tests=count,log_per_site_leading=str(lead)),sort_keys=True))
