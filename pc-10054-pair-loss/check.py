"""Python 3, standard library. The logarithm brackets are exact rationals."""
from collections import Counter
from fractions import Fraction as Q
from math import isqrt

def eq(a,b):
    if a!=b:raise ArithmeticError((a,b))
def s(letters):return Counter({''.join(sorted(set(letters))):1}) if letters else Counter()
def lin(*terms):
    z=Counter()
    for a,f in terms:
        for k,v in f.items():z[k]+=a*v
    return {k:v for k,v in z.items() if v}
def I(x,y,c=''):
    return lin((1,s(x+c)),(1,s(y+c)),(-1,s(x+y+c)),(-1,s(c)))
def Z(a,b,c,d):
    return lin((2,I(a,b,c)),(1,I(a,c,b)),(1,I(b,c,a)),(1,I(a,b,d)),(1,I(c,d)),(-1,I(a,b)))
z=Z(*'ABCD')
T=lin((1,s('A')),(1,s('B')),(1,s('C')),(-1,s('ABC')))
eq(z,lin((4,T),(-3,I('A','B')),(-3,I('A','C')),(-3,I('B','C')),(1,I('A','B','D')),(1,I('C','D'))))
def many(triples):return lin(*[(1,I(*t))for t in triples])
lhs=lin((1,many([('X','Y',u)for u in 'CDR']+[('C','D'),('X','R','Y'),('Y','R','X')])),(3,I('CD','R','XY')),(-1,I('X','Y')))
rhs=many([('C','D','R'),('C','R','X'),('C','R','Y'),('C','R','DXY'),
          ('D','R','X'),('D','R','Y'),('D','R','CXY'),('X','Y','CR'),('X','Y','DR'),
          ('X','R','CDY'),('Y','R','CD')])
eq(lhs,rhs)
print("Both entropy identities hold coefficient by coefficient.")
# For d=1/64, bracket the only two non-diagonal eigenvalues.
d=Q(1,64);p=(1-d)/4
atoms={'0000':p,'0101':p,'0110':p,'1111':p,'1110':d}
eq(sum(atoms.values()),1)
eq(p-(p*d/4)/d-(p*p/4)/p,p/2)
for n in range(1,15):
    eq(min(atoms.get(format(n,'04b'),0),atoms.get(format(15-n,'04b'),0)),0)
def root(x):
    b=10**15
    a=isqrt(x.numerator*b*b//x.denominator)
    return Q(a,b),Q(a+1,b)
# ln x = 2(sum z^(2j+1)/(2j+1)), z=(x-1)/(x+1).
# Scale to [1,2] first. Bound the omitted positive series by a geometric tail.
def base(x):
    if not 1<=x<=2:raise ArithmeticError
    z=(x-1)/(x+1);m=18
    l=2*sum(z**(2*j+1)/(2*j+1)for j in range(m))
    return l,l+2*z**(2*m+1)/((2*m+1)*(1-z*z))
l2,u2=base(Q(2))
def neglog2(x):
    if not 0<x<=1:raise ArithmeticError
    r=0
    while x<1:x*=2;r+=1
    l,u=base(x)
    return max(0,r-u/l2),r-l/u2
def h(a,b):
    return a*neglog2(b)[0],b*neglog2(a)[1]
def entropy(sub,coherence=True):
    groups=Counter()
    for bits,prob in atoms.items():groups[''.join(bits['ABCD'.index(c)]for c in sub)]+=prob
    terms=[]
    if sub=='ABC' and coherence:
        a,b=groups.pop('000'),groups.pop('111')
        r,t=root((a-b)**2+p*d)
        terms.extend([h((a+b-t)/2,(a+b-r)/2),h((a+b+r)/2,(a+b+t)/2)])
    terms.extend(h(x,x)for x in groups.values())
    return tuple(map(sum,zip(*terms)))
def bracket(c,coh=True):
    l=u=Q(0)
    for subset,w in c.items():
        a,b=entropy(subset,coh)
        l+=min(w*a,w*b);u+=max(w*a,w*b)
    return l,u
ing=lin((1,I('A','B','C')),(1,I('A','B','D')),(1,I('C','D')),(-1,I('A','B')))
for name,(a,b),lo,up in [('Ingleton',bracket(ing),-107,-106),('Z',bracket(z),290,291),('measured',bracket(z,False),268,269)]:
    if not Q(lo,1000)<a<=b<Q(up,1000):raise ArithmeticError((name,float(a),float(b)))
    print(name,'is strictly inside', (lo/1000,up/1000))

# Section 5. Binary readouts and the lower bound in the cited Eq. (5).
def bound(terms):
    lo=hi=Q(0)
    for j,(x,y) in terms:
        lo+=min(j*x,j*y)
        hi+=max(j*x,j*y)
    return lo,hi
def binary(x):
    return bound([(1,h(x,x)),(1,h(1-x,1-x))])
def centered(x):
    return binary((1+x)/2)
one=(Q(1),Q(1))
k=512
eps=Q(1,k*k+1)
overlap=2*k*eps
eq(overlap**2,4*eps*(1-eps))
for prob in (3*p,p):
    products=[x*y for x in (prob,1-prob) for y in ((1+overlap)/2,(1-overlap)/2)]
    eq(len(set(products)),4)
G=centered(overlap)
J=centered(overlap**2)
noise=binary(eps)
zflag=bound([(1,one),(3,J),(-4,G)])
ingflag=bound([(1,one),(1,J),(-2,G)])
loss=bound([(1,G),(-1,one),(1,noise)])
gain=bound([(1,bracket(z)),(-1,bracket(z,False))])
t0=bound([(Q(1,4),gain)])
old_bound=bound([(1,gain),(1,zflag),(-1,one)])
new_floor=bound([(1,t0),(-6,loss)])
full_ing=bound([(1,bracket(ing)),(1,ingflag)])
def below(v,r):
    if not v[1]<r:raise ArithmeticError(v)
def above(v,r):
    if not v[0]>r:raise ArithmeticError(v)
above(loss,0)
below(loss,Q(1,10000))
below(old_bound,Q(-96,100))
above(new_floor,Q(47,10000))
below(full_ing,Q(-9,100))
print('4x4x4x4 comparison. Local eigenbases are nondegenerate.')
print('Both selected losses lie in (0, 0.0001).')
print('Claim 3(c), Eq. (5) on the joint registers is below -0.96.')
print('The signed criterion exceeds 0.0047. Ingleton is below -0.09.')
