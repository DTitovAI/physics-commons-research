"""Exact rational tests of the multimode update and the row-selection test."""
from fractions import Fraction as F
from random import Random
assert __debug__
rng=Random(91212)
def tr(a):return list(map(list,zip(*a)))
def mul(a,b):
    bt=tr(b)
    return [[sum((x*y for x,y in zip(u,v)),F(0)) for v in bt] for u in a]
def scale(a,s):return [[s*x for x in row] for row in a]
def sub(a,b):return [[x-y for x,y in zip(u,v)] for u,v in zip(a,b)]
def diag(x):return [[F(v) if i==j else F(0) for i in range(len(x))] for j,v in enumerate(x)]
def eye(n):return diag([1]*n)
def om(m):
    return [[F((1 if i%2==0 else -1) if j==i^1 else 0) for j in range(2*m)] for i in range(2*m)]
def det(a):
    a=[r[:] for r in a]
    d=F(1)
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:return F(0)
        if i!=j:
            d=-d
            a[i],a[j]=a[j],a[i]
        d*=a[i][i]
        for j in range(i+1,len(a)):
            s=a[j][i]/a[i][i]
            for k in range(i,len(a)):a[j][k]-=s*a[i][k]
    return d
def adj(a):return [[a[1][1],-a[0][1]],[-a[1][0],a[0][0]]]
def inv(a):return scale(adj(a),1/det(a))
def rot(t):
    c=(1-t*t)/(1+t*t)
    s=2*t/(1+t*t)
    return [[c,-s],[s,c]]
def turn(a,i,j,t):
    r=rot(t)
    a[i],a[j]=mul(r,[a[i],a[j]])
def pair(z):return [1/(nu+z),z/(1+nu*z)]
tested=bad=physical=nonphysical=0
for m in (3,4,5,6):
    for seed in range(10):
        nu=F(5+seed,3)
        c=1/(nu**2-1)
        d=c*nu
        o=eye(2*m)
        for i in range(m):
            phase=F(1,3) if (seed<6 and i<m-1) else F(rng.randint(-6,6),5)
            turn(o,2*i,2*i+1,phase)
        for i in range(1,m):
            a=F(rng.randint(1,7),9)
            for j in (0,1):turn(o,j,2*i+j,a)
        zs=[F(i+1,m+2) for i in range(m)]
        if seed>=6:zs[:2]=[F(1,100000)]*2
        K=mul(mul(o,diag(sum([pair(z) for z in zs],[]))),tr(o))
        k=[r[:2] for r in K[:2]]
        Y=[r[2:] for r in K[:2]]
        R=[r[2:] for r in K[2:]]
        w=sub(scale(eye(2),d),k)
        g=det(w)-c*c
        assert g>0
        Ti=mul(mul(o[:2],diag([1/x for z in zs for x in pair(z)])),tr(o[:2]))
        sig=inv(Ti)
        D=d*(k[0][0]+k[1][1])-c
        f=det(sub(k,sig))-g
        V=sub(k,scale(adj(Ti),D))
        assert D*det(Ti)*f==det(V)-g
        if seed<6:assert f<=0
        elif f>0:bad+=1
        for t,z0 in [(F(0),F(0)),(F(1,2),F(0)),(F(-1),F(0)),(F(0),F(1)),(F(-1,3),F(1,2))]:
            q=rot(t)
            target=mul(mul(q,diag(pair(z0))),tr(q))
            delta=sub(target,k)
            if det(delta)>=0:continue
            R2=sub(R,scale(mul(mul(tr(Y),inv(delta)),Y),-1))
            w2=sub(scale(eye(len(R2)),d),R2)
            J=om(m-1)
            assert mul(mul(w2,J),w2)==scale(J,c*c)
            assert det(delta)*det(R2)==det(R)*det(sub(target,sig))
            assert all(det([r[:i] for r in w2[:i]])>0 for i in range(1,len(w2)+1))
            if det(R2)>0:
                assert all(det([r[:i] for r in R2[:i]])>0 for i in range(1,len(R2)+1))
                physical+=1
            if det(R2)<0:nonphysical+=1
        tested+=1
assert bad and physical and nonphysical
print("exact Schur identities",tested)
print("aligned-row tests",24)
print("unrestricted rows failing the sign test",bad)
print("sample updates with positive / negative residual determinant",physical,nonphysical)
