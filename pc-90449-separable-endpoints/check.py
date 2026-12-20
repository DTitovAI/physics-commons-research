"""Standard library only. Exact rational bounds and independent numerical twirls."""
from fractions import Fraction as F
from math import isqrt,sqrt,sin,cos,pi
from itertools import product,combinations
assert __debug__
def root(n):
    m=10**25
    a=isqrt(n*m*m)
    assert a*a<n*m*m<(a+1)**2
    return F(a,m),F(a+1,m)
rl,rh=root(2)
sl,sh=root(6)
b=F(3,11)
al,ah=(33-12*sh)/25,(33-12*sl)/25
cl,ch=(24*rl-33)/7,(24*rh-33)/7
x=F(1,7)
assert 0<cl<ch<x<al<ah<b
tl,th=(al-ch)/(b-cl),(ah-cl)/(b-ch)
yl,yh=(al-x)/(b-x),(ah-x)/(b-x)
assert 0<6*yh<tl<th<7*yl<1
assert F(6631,1000)<tl/yh<th/yl<F(6632,1000)
print('Exact enclosures: 0 < c < 1/7 < a < b, 6.631 < t/s < 6.632')
# Arithmetic in Q(sqrt(D)) for the two zero conditions and the twirls.
def add(*args):
    return tuple(sum(q) for q in zip(*args))
def scale(c,u):
    return (c*u[0],c*u[1])
def mul(x,y):
    return (x[0]*y[0]+D*x[1]*y[1],x[1]*y[0]+x[0]*y[1])
def rat(x):
    return (F(x),F(0))
def compare_alpha(x,alpha):
    assert scale(4,x)==scale(3,mul(alpha,add(rat(1),scale(-1,x))))
D=2
ac=(F(-1,2),F(1,2))
compare_alpha((F(-33,7),F(24,7)),ac)
assert add(scale(4,mul(ac,ac)),scale(4,ac),rat(-1))==rat(0)
D=6
aa=(F(-1),F(1,2))
a=(F(33,25),F(-12,25))
compare_alpha(a,aa)
assert add(scale(4,mul(aa,aa)),scale(8,aa),rat(-2))==rat(0)
def weights(q):
    q2=mul(q,q)
    return (add(rat(F(1,2)),scale(-1,q),scale(F(1,4),q2)),
            add(q,scale(-1,q2)),scale(F(3,2),q2))
u,v,w=weights((F(4,5),-F(1,5)))
assert u==v and w==a and add(scale(4,u),w)==rat(1)
avg=[add(scale(F(3,11),i),scale(F(8,11),j))
     for i,j in zip(weights(rat(0)),weights(rat(F(1,2))))]
assert avg==[rat(F(2,11)),rat(F(2,11)),rat(b)]
print('Exact quadratic fields: rank-two zero, PPT zero, and both endpoint ensembles OK')
# Independent reconstruction in computational basis, including conjugations.
indices=list(product(range(3),repeat=2))
def target(x,a,b,c,d):
    tr=(a==b)*(c==d)
    p=0.5*((a==c)*(b==d)+(b==c)*(a==d))-tr/3
    e=tr*(1-3*(a==2))*(1-3*(c==2))/6
    return (1-x)*(p-e)/4+x*e
def orbit(q,reflections=True):
    for i in range(5):
        h=2*pi*i/5
        for sig in ([1,-1] if reflections else [1]):
            f=sqrt(.5-q)
            g=sig*1j/sqrt(2)
            vec=[f*cos(h)-g*sin(h),f*sin(h)+g*cos(h),sqrt(q)]
            assert abs(sum(z*z for z in vec))<1e-14
            yield [vec[a]*vec[b] for a,b in indices]
def err(x,mixture,reflect=True):
    E=[[0j]*9 for _ in indices]
    for weight,q in mixture:
        a=list(orbit(q,reflect))
        for arr in a:
            for i,j in product(range(9),repeat=2):
                E[i][j]+=weight*arr[i]*arr[j].conjugate()/len(a)
    return max(abs(E[i][j]-target(x,*indices[i],*indices[j])) for i,j in product(range(9),repeat=2))
a0=(33-12*sqrt(6))/25
mix=[(1,(4-sqrt(6))/5)]
assert err(a0,mix)<1e-14 and err(float(b),[(3/11,0),(8/11,.5)])<1e-14
assert err(a0,mix,False)>1e-3
for x in [a0,(24*sqrt(2)-33)/7,1/7]:
    alpha=4*x/(3*(1-x))
    d=[1,1,-2]
    for (i,j),(k,l) in product(indices,repeat=2):
        entry=target(x,i,l,k,j)*8/(1-x)
        formula=(i==k)*(j==l)+(i==j)*(k==l)+((3*alpha-1)*d[i]*d[j]-2)*(i==l)*(j==k)/3
        assert abs(entry-formula)<1e-14
print('Numerical: full 9x9 endpoint twirls and PT identity within 1e-14. Omitting reflections fails.')
# Exhaust all vertices of the normalized decreasing set-function polytope for n<=4.
for n in range(1,5):
    m=1<<n
    bad=False
    count=0
    weights=[bin(i).count('1') for i in range(m)]
    for mask in range(1,1<<m,2):
        used={i for i in range(m) if (mask>>i)&1}
        if any(i^(1<<k) not in used for i in used for k in range(n) if i&(1<<k)):continue
        count+=1
        def expectation(s):return sum((-s)**weights[j] for j in used)
        assert expectation(F(1,n))>=0
        bad |= expectation(F(1,n)+F(1,100))<0
    assert bad
    print('Normalized scalar downsets, n=%d: %d nonempty, threshold 1/n sharp for this relaxation'%(n,count))
# For the reversal obstruction verify the swaps generate all 24 permutations.
seen={(0,1,2,3)}
for _ in range(6):
    for p in list(seen):
        for i in range(3):
            seen.add(p[:i]+(p[i+1],p[i])+p[i+2:])
assert len(seen)==24
# A pure entangled symmetric state obtained with identity local maps has R=|u><u|.
# A skew z orthogonal to u violates the reversed kernel constraint.
u=[int(i==j) for i,j in indices]
z=[int((i,j)==(0,1))-int((i,j)==(1,0)) for i,j in indices]
assert sum(a*b for a,b in zip(u,z))==0 and sum(v*v for v in z)*sum(v*v for v in u)==6
print('Outer-index permutations: 24. Pure entangled symmetric control violates reversed kernel inclusion.')
