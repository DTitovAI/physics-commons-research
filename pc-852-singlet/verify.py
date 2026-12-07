"""Exact certificate for the one-sided singlet bound and the restricted converse.
Standard Python >=3.9, plus a C++17 compiler for the converse. No optimizer.
Use python3 -I -B verify.py [--upper-only]. All controls survive python -O.
"""
from pathlib import Path
from itertools import product
from collections import Counter
from math import comb,isqrt,gcd
from fractions import Fraction as F
import subprocess,sys,tempfile
ROOT=Path(__file__).resolve().parent
R=range(6)
S=((0,-1,-1,1,1,-1),(-1,0,-1,1,-1,1),(-1,-1,0,-1,1,1),
   (1,1,-1,0,1,1),(1,-1,1,1,0,1),(-1,1,1,1,1,0))
def check(x,msg):
    if not x: raise ArithmeticError(msg)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def key(a): return dot(a,a), sum(x*dot(row,a) for x,row in zip(a,S))
def canon(a): return next((x for x in a if x),0)>0
ALL=list(product((-1,0,1),repeat=6))
TYPES=((1,0),(2,-2),(3,2),(6,10))
W={(2,-2):2,(3,2):1,(6,10):2}
V=[(a,W[key(a)]) for a in ALL if canon(a) and key(a) in W]
# Directions before normalization. Each coordinate is a+b*phi, phi^2=1+phi.
o=(0,0);p=(1,0);m=(-1,0);q=(0,1);h=(0,-1)
X=((o,p,h),(o,p,q),(p,h,o),(p,q,o),(q,o,m),(q,o,p))
def prodphi(z,w):
    a,b=z;c,d=w
    return a*c+b*d,a*d+b*c+b*d
def gram(i,j):
    l=[prodphi(a,b) for a,b in zip(X[i],X[j])]
    return tuple(map(sum,zip(*l)))
# Fixed point bounds: lb/D <= true value <= ub/D.
D=10**18
rho=isqrt(D**2//5) # floor(D/sqrt(5))
def squared(k,t,upper):
    return k*D*D+t*D*(rho+int((t>=0)==upper))
LO=[isqrt(squared(k,t,False)) for k,t in TYPES]
HI=[isqrt(squared(k,t,True))+1 for k,t in TYPES]
HI[0]=D
def lb(z):return sum(a*(l if a>=0 else u) for a,l,u in zip(z,LO,HI))
def ub(z):return -lb([-a for a in z])
coeff=(-54,30,30,12)
def upper():
    check(all(gram(i,j)==((2,1) if i==j else (0,S[i][j])) for i,j in product(R,repeat=2)),'icosahedral coordinates')
    check(prodphi((-1,2),(0,1))==(2,1),'sqrt(5) phi=2+phi')
    check(all(dot(S[i],S[j])==5*(i==j) for i,j in product(R,repeat=2)),'conference matrix')
    mult=Counter(key(v) for v,_ in V)
    check(mult=={(2,-2):15,(3,2):30,(6,10):6},'coefficient families')
    def value(a):return sum(w*abs(dot(a,v)) for v,w in V)-9*dot(a,a)
    scores=[value(a) for a in ALL]
    best=[max(z for a,z in zip(ALL,scores) if dot(a,a)==i) for i in range(7)]
    check(best==[0,28,40,48,48,48,48],'classical bound')
    check(all(i==sum(w for v,w in V if key(v)==t) for i,t in zip(coeff[1:],TYPES[1:])),'quantum coefficients')
    low=F(48*D,ub(coeff)); high=F(48*D,lb(coeff))
    check(F(63509207805479045,10**17)<low<high<F(63509207805479046,10**17),'threshold')
    check(high<F(7,11) and F(1,high)>F(11,7),'planar gap')
    print('Bell test: 6 x 51 settings. Classical maxima by click count:',best)
    print('729 patterns; equality count:',scores.count(48))
    print('Threshold strictly between 0.63509207805479045 and 0.63509207805479046')
    print('K_D >= reciprocal threshold, strictly greater than 11/7.')
    # Optional second application to a one-bit prepare-and-measure test.
    signs='-+-++--+----+++-+--+---+++++++++-+++---++++-+-++---'
    check(len(signs)==len(V)==51,'orientation')
    A=[tuple((1 if h=='+' else -1)*w*v[i]*(1 if i==0 else -1) for i in R)
       for h,(v,w) in zip(signs,V)]
    check([sum(c) for c in zip(*A)]==[9]*6,'column sums')
    U=list(product((-1,1),repeat=6))
    bit=max(sum(max(dot(v,r),dot(v,s)) for v in A) for r,s in product(U,repeat=2))
    check(bit==102,'bit bound')
    # H = sum w vv^T / norm(X^T v), in the notation of section 5.
    for k,diag,off in zip(TYPES[1:],[10,15,12],[-2,2,4]):
        for i,j in product(R,repeat=2):
            check(sum(w*v[i]*v[j] for v,w in V if key(v)==k)==
                  (diag if i==j else off*S[i][j]),'tangent matrix')
    c=10*F(D,HI[1])+15*F(D,HI[2])+12*F(D,HI[3])
    d=-2*F(D,LO[1])+2*F(D,HI[2])+4*F(D,HI[3])
    check(c>18 and d>0,'tangent slopes')
    print('Prepare/measure: 4096 codebook pairs, classical 102, no-click 54. Tangent identities PASS.')
# The column vector of four signed-orbit masses, before normalization, is
# B [1,l2,l3,l6]^T / 8. The classes below identify generator lines only.
GROUP=((4,4),(3,6),(4,8),(5,8))
B=((3,45,-15,-6),(-30,-10,-10,20),(-36,0,60,-24),(54,-30,-30,12))
M=((20,15,20,25),(24,18,20,22),(36,33,40,43),(60,60,60,70))
def lower():
    check([sum(q)*6 for q in zip(*B)]==list(coeff),'mass sum')
    check(all(lb(z)>0 for z in B),'positive masses')
    check(all(dot(u,z)==240*(i==j) for i,u in enumerate(M) for j,z in enumerate(zip(*B))),'inverse')
    L=[[a for a in ALL if canon(a) and key(a)==k] for k in GROUP]
    check(list(map(len,L))==[30,10,15,30],'generators')
    for i in R:
        check([30*sum(abs(a[i]) for a in g)//len(g) for g in L]==list(M[0]),'click')
    # Inclusion of coordinate units in the span follows e.g. from the
    # columns of type (4,4) below. Verify rank by rational elimination.
    gen=sum(L,[])
    E=[]
    for a in gen:
        v=list(map(F,a))
        for j,u in E:v=[x-v[j]*y for x,y in zip(v,u)]
        if any(v):
            j=next(i for i,x in enumerate(v) if x)
            E.append((j,[x/v[j] for x in v]))
    check(len(E)==6,'generator rank')
    txt=''.join(' '.join(map(str,a))+'\n' for a in gen)
    with tempfile.TemporaryDirectory() as directory:
        exe=Path(directory)/'rays'
        subprocess.run(['c++','-std=c++17','-O3',str(ROOT/'rays.cpp'),'-o',str(exe)],check=True)
        out=Path(directory)/'directions'
        with out.open('w') as f:
            r=subprocess.run([str(exe)],input=txt,stdout=f,stderr=subprocess.PIPE,text=True,check=True)
        counts=tuple(map(int,r.stderr.split()))
        check(counts==(comb(85,5),30527286,742032),'ray counts')
        print('All five-subsets, independent, distinct rays modulo sign:',counts,flush=True)
        ties=Counter();n=0;gap=None
        with out.open() as f:
            for line in f:
                z=tuple(map(int,line.split()))
                a,b,c,d,e,h=z
                # 30 times the orbit means, exact integers.
                u=[(30//len(g))*sum(abs(a*i+b*j+c*k+d*l+e*m+h*r) for i,j,k,l,m,r in g) for g in L]
                k,t=key(z)
                if (k,t) in TYPES and tuple(u)==M[TYPES.index((k,t))]:
                    ties[k,t]+=1
                else:
                    # Compare (u B . lengths)/240 to sqrt(k+t/sqrt(5)).
                    w=lb([dot(u,col) for col in zip(*B)])
                    right=squared(k,t,True)
                    check(w>0 and w*w>240**2*right,('failed direction',z))
                    g=w-240*(isqrt(right)+1)
                    if gap is None or g<gap:gap=g
                n+=1
        check(n==counts[-1] and ties==Counter({(1,0):6,(2,-2):15,(3,2):30,(6,10):6}),'contacts')
        check(gap>240*D*28//1000,'strict margin')
        print('Exact contacts:',dict(ties))
        print('Other',n-sum(ties.values()),'primitive normals: unnormalized support gap > 0.028.')
if __name__=='__main__':
    check(sys.argv[1:] in ([],['--upper-only']),'arguments')
    upper()
    if len(sys.argv)==1:lower()
    print('PASS')
