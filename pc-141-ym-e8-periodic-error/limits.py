"""Analytic examples and numerical controls. No random inputs or fit."""
from fractions import Fraction as F
from math import exp, expm1, fsum, log, log1p, sqrt, acosh, cosh
import json

def prob(S):
    return [s/fsum(S) for s in S]

def expectation(p,x):
    return fsum(a*b for a,b in zip(p,x))

# One probe and its square have different signed errors.
p=[F(2,5),F(7,20),F(1,4)]
d=[0,5,-7]
assert sum(a*b for a,b in zip(p,d))==0
assert sum(a*b*b for a,b in zip(p,d))==21
# Degree two cardinal vector on this profile.
X=[1-a for a in p]
P=[(X[1]-x)*(X[2]-x)/((X[1]-X[0])*(X[2]-X[0])) for x in X]
assert P==[1,0,0]
for data in [d,[b*b for b in d]]:
    m=sum(a*b for a,b in zip(p,data))
    W=sum(a*t*(b-m) for a,t,b in zip(p,P,data))
    assert W/p[0]==data[0]-m

# Limit where no density remains outside the top cluster.
rows=[]
for count in [2,3,5,11]:
    for mesh in [128,4096,131072,4194304]:
        a=prob([exp(-j/mesh) for j in range(count)])
        v=[1]+[-1/(count-1)]*(count-1)
        m=expectation(a,v)
        b=[t-m for t in v]
        C=expectation(a,[t*t for t in b])
        defect=abs(b[0]**2-C*(count-1))
        for stride in [1,mesh]:
            tau=stride/mesh
            X=[-expm1(tau*log(t))/tau for t in a]
            for l in range(5):
                W=expectation(a,[x**l*t for x,t in zip(X,b)])
                assert abs(W)<500/mesh
        assert defect<3*count/mesh
    rows.append([count,round(C,7),round(b[0]**2,7),round(defect,8)])

# Fixed k followed by refinement, including a spectator. Products of
# active basis matrices have a single path in the energy basis.
spectator=[.4,.35,.25]
examples=0
for L in [3,8,15,22]:
    for N in [4,16,64]:
        M=N*L
        p=[w*v for w in spectator for v in prob([1,exp(-L)])]
        a=[0,1]*3
        for inner in [0,1]:
            for j in [N//2,N,2*N]:
                s=j/N
                u=[exp((i-inner)*s) for i in a]
                for start in (0,1):
                    d=[y*int(i==start) for i,y in zip(a,u)]
                    m=expectation(p,d)
                    assert abs(d[0]-m)<=(1+exp(s))*exp(-L)+1e-14
                    for tau in (1/M,1):
                        X=[-expm1(tau*log(t))/tau for t in p]
                        # Direct degree-one compression in the orthonormal
                        # basis 1 and (X-EX)/sigma.
                        x=expectation(p,X)
                        var=expectation(p,[(b-x)**2 for b in X])
                        y=expectation(p,[b*(b-x)**2 for b in X])/var
                        gap=sqrt((x-y)**2+4*var)
                        left=(x+y-gap)/2
                        right=left+gap
                        q=exp(log1p(-tau*left)/tau)
                        P=[(right-b)/gap for b in X]
                        V=expectation(p,[t*t for t in P])
                        W=expectation(p,[t*(e-m) for t,e in zip(P,d)])
                        C=expectation(p,[(e-m)**2 for e in d])
                        assert abs(expectation(p,P)-V)<1e-12
                        assert q<=p[0]+1e-12 and p[0]<=V+1e-12
                        assert (d[0]-m-W/V)**2<=C*(1/q-1/V)+1e-12
                        examples+=1
# Trial polynomial, including points beyond the cutoff from section 4.
rates=0
for n in [1,4,16,64]:
    for delta in [.1,1,3]:
        R=64*n+2*delta
        denominator=cosh(n*acosh((R+delta)/(R-delta)))
        assert 1/denominator<=2*exp(-2*n*sqrt(delta/R))*(1+1e-12)
        for y in [R*1.01,R*1.1,R*2]:
            log_cost=log(y)-y+2*log(cosh(n*acosh((2*y-R-delta)/(R-delta)))/denominator)
            assert log_cost<=log(R)-R+2*n*log(8)
            rates+=1
print(json.dumps(dict(single_and_square=[0,-21],collision_d_C_error2_defect=rows,
                       active_spectator_degree_one=examples,tail_points=rates)))
