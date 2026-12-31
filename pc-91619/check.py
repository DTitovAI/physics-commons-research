"""Independent small array tests plus rational sample joins. Standard library."""
import math
from fractions import Fraction as Q
from random import Random

def sweep(v):
    # Back-propagate the full triangle (B23) one row at a time.
    for a in range(len(v)-1,-1,-1):
        y=0.0
        row=[0.0]*a
        for t in range(a,-1,-1):
            z=v[t]
            s=1.0/(a-t+1)
            c=math.sqrt(1-s*s)
            h,w=c*y+s*z,c*z-s*y
            if t<a:
                row[t]=w
            else:
                assert w==0
            y=h
        yield a,y
        v=row

def triangles():
    rng=Random(11019)
    tested=0
    for m in range(1,61):
        D=m+1
        T=[D*j/(D-j) for j in range(m+1)]
        w=[y-x for x,y in zip(T,T[1:])]
        for step in range(m+10):
            if step<m:
                b=[float(j<=step) for j in range(m)]
            else:
                b=[rng.uniform(-1,1) for _ in w]
            norm=math.sqrt(sum(t*x*x for x,t in zip(b,w)))
            v=[x*math.sqrt(t)/norm for x,t in zip(b,w)]
            H=dict(sweep(v))
            mass=first=prefix=0.
            for i,(x,t) in enumerate(zip(b,w)):
                first+=t*x/norm
                mass+=t*(x/norm)**2
                assert abs(prefix-(mass-first**2/T[i+1]))<1e-11
                prefix+=H[i]**2
                tested+=1
            assert abs(prefix-1)<1e-11
    print("Direct triangular rotation vs variance: %d prefixes within 1e-11"%tested)

def steps(s):
    # Two/three height levels are small, independent tests, not the limiting profile.
    m=5000*s
    D=m+1
    T=lambda j:Q(D*j,D-j)
    weights=[]
    P=M=Q(0)
    G=[Q(0)]
    F=[]
    for j in range(1,16*s+1):
        w=T(j)-T(j-1)
        b=Q(1) if T(j)<=s else (Q(1,2) if T(j)<=4*s else Q(1,4))
        if T(j)>16*s:
            break
        weights.append(w*b*b)
        M+=weights[-1]
        P+=w*b
        G.append(M)
        F.append(M-P**2/T(j))
    assert min(weights)/M>=Q(1,m)
    assert 3*(len(weights)-1)<=2*m
    def entry(i):
        assert 0<=i<m
        return F[i]/M if i<len(F) else 1-P**2/(M*T(i+1))
    return m,[v/M for v in G],entry

def joins():
    cuts=0
    for s in [16,32,64]:
        m,_,entry=steps(s)
        old,G,_=steps(6*s)
        assert 2*old>=3*m and len(G)-1<=m
        margin=min((1-Q(24,old))*G[i]-entry(i)-Q(1,10*m) for i in range(1,len(G)))
        assert margin>0
        cuts+=len(G)-1
    print("Finite ratio-six joins with compensation allowances: %d exact rational cuts"%cuts)

def slopes():
    count=0
    for c in (3.1,3.5,3.9,3.99,3.999,3.9999):
        for i in range(-5000,5001):
            a=i/10000
            window=c if i==0 else -math.expm1(-2*a*c)/(2*a)
            assert (a+.5)**2*window<1.0
            count+=1
    # At slope zero the squared convolution equals 4.
    assert -math.expm1(-2e-8*4.001)/(2e-8)>1/(.5+1e-8)**2
    print("Constant-slope inequalities below 4: %d samples"%count)

if __name__=='__main__':
    # With only the first exit occupied, a one-interval cut is exactly zero.
    # The entrance prefix at i=1 actually requires two intervals.
    assert abs(dict(sweep([1.,0.]))[0]**2-.75)<1e-12
    print("Index control m=2: first entrance mass 3/4 versus 0 with one index missing")
    triangles()
    joins()
    slopes()

