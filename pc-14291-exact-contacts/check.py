"""Independent finite tests. No package dependencies. These checks do not test MD."""
from itertools import combinations,product
from fractions import Fraction as Q
from random import Random

def vacancy(n,edges,cap):
    used={}
    def aug(e,seen):
        for v in edges[e]:
            for i in range(cap):
                key=(v,i)
                if key in seen: continue
                seen.add(key)
                if key not in used or aug(used[key],seen):
                    used[key]=e
                    return True
        return False
    for i in range(len(edges)): aug(i,set())
    return len(edges)-len(used)

def excess(n,edges,cap):
    f=[0]*(1<<n)
    for i,j in edges: f[(1<<i)|(1<<j)]=1
    for i in range(n):
        for x in range(1<<n):
            if x>>i&1:f[x]+=f[x^(1<<i)]
    return max(a-cap*bin(x).count("1") for x,a in enumerate(f))

cases=0
for n in range(2,6):
    edges=list(combinations(range(n),2))
    for code in range(1<<len(edges)):
        chosen=[e for k,e in enumerate(edges) if code>>k&1]
        for d in (1,2,3):
            assert vacancy(n,chosen,d)==excess(n,chosen,d)
            cases+=1
g=Random(14291)
for n in (7,8,9,10):
    for k in range(40):
        edges=[ij for ij in combinations(range(n),2) if g.random()<(k+1)/40]
        assert vacancy(n,edges,3)==excess(n,edges,3)
        cases+=1
# A combinatorial test only. No claim that this is a contact graph.
edges=list(combinations(range(8),2))
assert 2*len(edges)/10<6 and excess(10,edges,3)==4
print("Matching versus induced excess:",cases,"finite checks passed.")
print("Abstract whole-average trap: mean degree 5.6, subpopulation excess 4.")

def dot(x,y):
    return -x[0]*y[0]+sum(i*j for i,j in zip(x[1:],y[1:]))
L,S=Q(5,3),Q(4,3)
x,y=(1,0,0,0),(L,S,0,0)
assert dot(x,x)==dot(y,y)==-1 and dot(x,y)==-L
tests=flat=0
for a,b,c,d,e in product(range(-2,3),repeat=5):
    u=(0,a,b,c)
    v=(S*a,L*a,d,e)
    assert dot(u,x)==dot(v,y)==0 and dot(u,y)+dot(x,v)==0
    # Second derivative of the hyperbolic cosine from the ambient exponential.
    h=L*(dot(u,u)+dot(v,v))-2*dot(u,v)
    assert h==(L-1)*(b*b+c*c+d*d+e*e)+(b-d)**2+(c-e)**2
    assert (h==0)==(b==c==d==e==0)
    tests+=1
    if h==0:flat+=1
assert flat==5
print("First-order ties:",tests,"exact Hessian tests,",flat,
      "flat axial cases including zero.")
# A genuine tied pair. Moving both on their line by the same amount
# preserves distance. An equal transverse move strictly increases it.
for j in range(2,14):
    s=Q(1,2**j)
    C,T=(1+s*s)/(1-s*s),2*s/(1-s*s)
    start=(C,T,0,0)
    end=(C*L+T*S,T*L+C*S,0,0)
    assert -dot(start,end)==L
    w=s**3
    U,V=(1+w*w)/(1-w*w),2*w/(1-w*w)
    def normal(z):return (U*z[0],U*z[1],V,0)
    assert -dot(normal(start),normal(end))-L==(L-1)*V**2>0
print("12 equal axial slides preserve contact, all 12 transverse repairs open it.")
