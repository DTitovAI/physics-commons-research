"""Independent finite edge evolution and Haar purity contractions. Standard library."""
from collections import Counter, defaultdict
from itertools import product
from math import exp, sqrt, log, factorial
from fractions import Fraction as F

A = ('II','ZI','IZ','ZZ')
N = ('II','ZI','XI','YI')
edges = ((0,1),(0,2),(1,2),(2,3),(3,4),(4,5),(5,6),(6,7))

def put(word, i, value):
    return word[:i]+(value,)+word[i+1:]

def move(vec, allowed):
    out=defaultdict(float)
    for w,c in vec.items():
        for i,j in edges:
            if w[i] in allowed and w[j] in allowed:
                out[w]+=c/(2*len(edges))
                out[put(put(w,i,w[j]),j,w[i])]+=c/(2*len(edges))
    return out

def dot(x,y):
    return sum(v*y.get(w,0.) for w,v in x.items())

def make():
    # columns of the 3-site path cosine basis, rescaled for coefficients 3,-14,32
    modes=((1,1,1),(1,0,-1),(1,-2,1))
    obs=defaultdict(float)
    for coeff,mode in zip((3,-14,32),modes):
        size=sqrt(sum(v*v for v in mode))
        factors=['IZ'] if coeff<0 else ['XI','XZ','YI','YZ']
        for i in (0,1):
            for f in factors:
                for b in ['IX','IY','ZX','ZY']:
                    for l,value in enumerate(mode):
                        if not value: continue
                        w=['II']*8
                        w[2]=w[i]=f
                        w[3]=w[4]=b
                        w[5+l]='ZI'
                        obs[tuple(w)]+=(-1)**i*(value/size)*sqrt(abs(coeff)/(2 if coeff<0 else 4))
    return obs

def correlation(obs,allowed,ts):
    vals=[0.]*len(ts)
    coeff=[exp(-len(edges)*t) for t in ts]
    step=obs
    for j in range(150):
        x=dot(obs,step)
        for i,t in enumerate(ts):
            vals[i]+=coeff[i]*x
            coeff[i]*=len(edges)*t/(j+1)
        step=move(step,allowed)
    return vals

def crossings():
    o=make()
    assert all(sum(x!='II' for x in w)<=5 for w in o)
    assert all(o[(w[1],w[0])+w[2:]]==-v for w,v in o.items())
    ts=[.5,2*log(2),2.,2*log(4),3.,4.]
    a=correlation(o,A,ts)
    n=correlation(o,N,ts)
    for t,ca,cn in zip(ts,a,n):
        x=exp(-t/2)
        f=4*exp(-3*t)*(exp(-1.5*t)-exp(-3*t))
        raw=(cn-ca)/f
        assert abs(raw-(3-14*x+32*x**3))<1.e-9
        print('t %.9f  scaled N-A gap % .9f'%(t,raw))
    assert n[0]>a[0] and n[2]<a[2] and n[4]>a[4]
    print('nonzero words',len(o),'squared norm',round(dot(o,o),8))

def purity(n,k,p):
    # Contraction by row/column sums, grouping words inside each row by histogram.
    sizes={}
    rows=[defaultdict(Counter),defaultdict(Counter)]
    mass={}
    for w in product(range(4),repeat=n):
        tag=tuple(w.count(i) for i in range(4))
        if tag not in sizes:
            d=factorial(n)
            m=F(1)
            for i,t in enumerate(tag):
                d//=factorial(t)
                m*=p[i]**t
            sizes[tag]=d
            mass[tag]=m
        rows[0][w[:k]][tag]+=1
        rows[1][w[k:]][tag]+=1
    total=F()
    for part in rows:
        for counts in part.values():
            total+=sum(mass[h]*v for h,v in counts.items())**2
            total+=sum(mass[h]**2*v*(sizes[h]-v)/(sizes[h]+1) for h,v in counts.items())
    total-=sum(2*mass[h]**2*d*d/(d+1) for h,d in sizes.items())
    return total

def tests():
    for m in (1,2,5,6):
        gap=(50*F(1,3)**m-14*F(1,2)**m)/122
        assert (gap>0)==(m<=2)
        print('control depth',m,'gap',gap)
    for p in ([F(1,4)]*4,[F(1),0,0,0],[F(1,2),F(1,4),F(1,6),F(1,12)],[F(1,2)]*2+[0,0]):
        s=sum(t*t for t in p)
        q=purity(2,1,p)
        assert q==2*s-(2*s*s+sum(t**4 for t in p))/3
        print('one edge mean A purity',q)
    for n in range(2,7):
        for k in range(1,n//2+1):
            pa=purity(n,k,[F(1,4)]*4)
            pn=F(2**k+2**(n-k),2**n+1)
            assert pa<=F(1,4**k)+F(1,4**(n-k))<pn
            assert pn<purity(n,k,[F(1),0,0,0])==1
            print('n',n,'cut',k,'balanced A',pa,'N',pn)
    assert sum(d*d*m for d,m in [(1,1)]*4+[(1,2)]*6)==16
    assert sum(d*d*m for d,m in [(1,4),(3,4)])==40

if __name__=='__main__':
    crossings()
    tests()
