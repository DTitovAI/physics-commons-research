"""Exact positive identity, differential and control cost. Python standard library."""
from collections import Counter
from fractions import Fraction as F
from math import comb, factorial
from itertools import product, permutations
from random import Random
assert __debug__

def echo():
    # Re-encode Zhang and Cui, section 6, without a downloaded sequence.
    parts=dict(P='XYYX',Q='YXXY',R='XXZYY')
    table=[('PQR','XYZ',7),('PQR','XZY',3),('PRQ','ZXY',1),
           ('RQP','XYZ',4),('RQP','ZXY',5),('QRP','XZY',5)]
    seq=''
    for order,s,n in table:
        w=''.join(parts[z] for z in order).translate(str.maketrans('XYZ',s))
        w+=w[::-1]
        if s[2]!='Z':w+=s[2]*10
        seq+=(w+w.translate(str.maketrans('XY','YX')))*n
    assert Counter(seq)==dict(X=600,Y=600,Z=380)
    seq+='Z'*220
    out=[]
    for z in seq:
        if out and out[-1][0]==z:out[-1][1]+=1+(z=='Z')
        else:out.append([z,1+(z=='Z')])
    return out

# Integer tensor coordinates of prefixes, scaled by word-length factorial.
step={'X':(1,1),'Y':(1,-1),'Z':(-1,0)}
units=[w for n in range(1,6) for w in product((0,1),repeat=n)]
def advance(g,z,d):
    a=step[z]
    for w in reversed(units):
        x=1
        for j in range(1,len(w)+1):
            x*=a[w[-j]]*d
            g[w]+=comb(len(w),j)*x*g[w[:-j]]
def shuffle(u,v):
    if not u or not v:yield u+v
    else:
        for t in shuffle(u[1:],v):yield u[:1]+t
        for t in shuffle(u,v[1:]):yield v[:1]+t
def moment(j,k,l):
    ws=[()]
    for block in [(0,)]*j+[(1,)]*k+[(1,0)]*l:
        ws=[r for u in ws for r in shuffle(u,block)]
    return Counter(w+(0,) for w in ws)
tests=[Counter({(a,):1}) for a in [0,1]]+[moment(0,1,0)]
tests+=[moment(j,k,l) for k,l,r in [(0,1,3),(2,0,3),(3,0,2),(4,0,1),(0,2,1),(2,1,1)] for j in range(r)]
def column(g,z):
    # Inserting the generator before its dwell. At identity the suffix
    # is the prefix inverse, with coefficients of signed reversed words.
    def coeff(w):
        n=len(w)
        return sum(comb(n-1,j)*g[w[:j]]*step[z][w[j]]*
                   (-1)**(n-1-j)*g[w[j+1:][::-1]] for j in range(n))
    return [F(sum(c*coeff(w) for w,c in f.items()),factorial(len(next(iter(f)))-1)) for f in tests]
word=echo()
T=sum(d for z,d in word)
print('identity count',len(word),'absolute length',T)
assert T==2400
g=Counter({():1})
cols=[]
pivots={}
idx=[]
for i,(z,d) in enumerate(word):
    if len(cols)<14:
        v=column(g,z)
        y=list(v)
        for j in range(14):
            if not y[j]: continue
            if j not in pivots:
                pivots[j]=[a/y[j] for a in y]
                idx.append(i+1)
                cols.append(v)
                break
            y=[a-y[j]*b for a,b in zip(y,pivots[j])]
    advance(g,z,d)
assert not any(g[w] for w in units)
assert len(cols)==14
print('identity verified for all',len(units),'words. Independent columns (1-based)',idx)
# Invert the differential at the word scaled to total length one.
size=14
mat=[[cols[j][i]/T**(len(next(iter(tests[i])))-1) for j in range(size)]+
     [F(i==j) for j in range(size)] for i in range(size)]
for j in range(size):
    k=next(i for i in range(j,size) if mat[i][j])
    mat[j],mat[k]=mat[k],mat[j]
    mat[j]=[v/mat[j][j] for v in mat[j]]
    for i in range(size):
        if i!=j:mat[i]=[x-mat[i][j]*y for x,y in zip(mat[i],mat[j])]
C=max(sum(abs(x) for x in row[size:]) for row in mat)
print('inverse norm below',int(C)+1)
assert idx==list(range(1,14))+[18] and len(word)==829
print('largest shuffle mass',max(sum(f.values()) for f in tests))
assert max(sum(f.values()) for f in tests)<=24
assert C<3*10**15
radius=F(1,10**20)
target=F(1,10**36)
H=24*14**2*2
assert H<10**4
assert C*H*radius<1 and C*target+C*H*radius**2/2<radius
assert radius*T<1 and 1+14*radius<2
for first,D in [(1,10**36),(3,10**12),(5,2*10**7)]:
    assert all(D**j*target>=1 for j in range(first,6))
    print('first allowed degree',first,'length bound',2*D)
assert (2*10**7)**3*target<1
print('box',target,'contraction checked')

# Algebraic moment comparisons for forward cycles, w reset and signed areas.
def times_poly(u,v):
    a=[F(0)]*(len(u)+len(v)-1)
    for i,x in enumerate(u):
        for j,y in enumerate(v): a[i+j]+=x*y
    return a
def run(seq,state=(F(0),F(0),F(0))):
    x,v,w=state
    sums=[F(0)]*5
    for z,h in seq:
        a,c=step[z]
        u=[v,c]
        r=[w,a*v,F(a*c,2)]
        u2=times_poly(u,u)
        items=[u2,times_poly(u2,u),times_poly(u2,u2),times_poly(r,r),times_poly(r,u2)]
        for j,p in enumerate(items):
            sums[j]+=sum(a*F(coef,i+1)*h**(i+1) for i,coef in enumerate(p))
        x,v,w=x+a*h,v+c*h,w+a*v*h+F(a*c,2)*h*h
    return (x,v,w),sums
assert run(word)==((0,0,0),[0]*5)
for h in (F(1,9),F(1,2),F(3)):
    cycle=[('X',h/2),('Y',h),('X',h/2)]
    end,total=run(cycle)
    assert end==(2*h,0,0) and total[0]==2*h**3/12 and total[1]==0
    assert run([('X',h),('Y',h)])[0]==(2*h,0,h*h)
print('independent path integrations: full reset, cycle costs and triangle areas OK')
rng=Random(91277)
for trial in range(48):
    seq=[(z,F(rng.randint(1,9),29)) for z in 'XYZ'+''.join(rng.choices('XYZ',k=12))]
    totals=[(z,sum(h for t,h in seq if t==z)) for z in 'XYZ']
    init=(F(-1),F(7,9),F(-1,4))
    def area(path):return run(path,init)[0][2]
    values=sorted((area(z),z) for z in permutations(totals))
    w=area(seq)
    assert values[0][0]<=w<=values[-1][0]
    # Splitting between extremal permutations is continuous and monotone
    # in this test. Only continuity is needed in the proof.
    low,high=F(0),F(1)
    for _ in range(10):
        p=(low+high)/2
        chk=[(z,h*p) for z,h in values[0][1]]+[(z,h*(1-p)) for z,h in values[-1][1]]
        if area(chk)<=w: high=p
        else: low=p
    assert high-low==F(1,1024)
print('48 exact signed-area brackets checked')
for i in [0,1,2]:
    sites=[F(1,4),F(1,2),F(3,4)]
    co=[[3,-10,8],[-3,16,-16],[1,-6,8]]
    assert all(sum(v*s**i for v,s in zip(col,sites))==int(i==j) for j,col in enumerate(zip(*co)))
print('Vandermonde row norms 21,35,15')

# Cross-check all fourteen coordinates by direct five-point integration
# (Boole's closed rule) instead of shuffles. Exact for every polynomial
# of degree at most five. The initial coordinates are always zero.
def integrate(seq):
    x=v=w=F(0)
    t=[F(0)]*11
    for z,h in seq:
        h=F(h)
        a,c=step[z]
        for j,weight in enumerate((7,32,12,32,7)):
            s=h*j/4
            u=x+a*s
            r=v+c*s
            p=w+a*(v*s+c*s*s/2)
            for k,g0 in enumerate((p,u*p,u*u*p,r*r,u*r*r,u*u*r*r,r**3,u*r**3,r**4,p*p,p*r*r)):
                t[k]+=a*h*weight*g0/90
        x,v,w=u,r,p
    return [x,v,w]+t
def tensor_coords(seq):
    z0=Counter({():1})
    for z,h in seq:advance(z0,z,F(h))
    return [sum(F(c*z0[w],factorial(len(w))) for w,c in test.items()) for test in tests]
for trial in range(32):
    seq=[(z,F(rng.randint(1,15),13)) for z in rng.choices('XYZ',k=17)]
    assert integrate(seq)==tensor_coords(seq)
print('32 paths: all fourteen shuffle coordinates checked against exact quadrature')
# Independent direct derivative for each of the fourteen columns. The
# even degrees cancel in the symmetric difference, leaving a quadratic
# polynomial in the step squared. Interpolate its value at zero.
for index,col in zip(idx,cols):
    deriv=[F(0)]*14
    for delta,weight in [(1,F(3,2)),(2,-F(3,5)),(3,F(1,10))]:
        tmp=[]
        for side in [-1,1]:
            perturbed=list(word)
            z,h=perturbed[index-1]
            perturbed[index-1]=z,h+F(delta*side,4)
            tmp.append(integrate(perturbed))
        for k in range(14):deriv[k]+=weight*(tmp[1][k]-tmp[0][k])*F(2,delta)
    assert col==deriv
print('14 differential columns checked by rational centered differences of degree five')
