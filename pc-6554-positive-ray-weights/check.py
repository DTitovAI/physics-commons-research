"""Exact small-instance tests of the certificate identities in proof.md."""
from fractions import Fraction as Q
from itertools import product

def dot(a,b):
    return sum(i*j for i,j in zip(a,b))

def det(a,b):
    return a[0]*b[1]-b[0]*a[1]

def pos(v):
    total=sum(v)
    return [Q(x,total) for x in v]

# Four output lines, one of them repeated. The normals are the same four lines.
U=[(1,0),(1,0),(0,1),(1,1),(1,-1)]
Y=U[:1]+U[2:]
rays=[(j,(s*u,s*v)) for j,(u,v) in enumerate(Y) for s in (1,-1)]

def decompose(y):
    for j,a in rays:
        if det(y,a)==0 and dot(y,a)>0:
            return [(j,a,Q(dot(y,a),dot(a,a)))]
    for j,a in rays:
        for k,b in rays:
            den=det(a,b)
            if not den:continue
            ca=Q(det(y,b),den)
            cb=Q(det(a,y),den)
            if ca<=0 or cb<=0:continue
            if all(abs(dot(y,u))==ca*abs(dot(a,u))+cb*abs(dot(b,u)) for u in U):
                return [(j,a,ca),(k,b,cb)]
    raise AssertionError(y)

def tests():
    L=[Q(0)]*len(Y)
    T=[[Q(0)]*len(U) for _ in Y]
    cases=0
    for y in product(range(-5,6),repeat=2):
        if y==(0,0):continue
        ay=[abs(dot(y,u)) for u in U]
        parts=decompose(y)
        assert all(sum(c*a[k] for j,a,c in parts)==y[k] for k in range(2))
        for raw in [[1]*5,[2,3,5,7,11],[19,1,1,1,1]]:
            w=pos(raw)
            charge=[Q(0)]*len(U)
            slack=[[-y[i]*y[k] for k in range(2)] for i in range(2)]
            for j,a,c in parts:
                aj=[abs(dot(a,u)) for u in U]
                shares=[w[i]*c*aa/ay[i] if aa else Q(0) for i,aa in enumerate(aj)]
                W=sum(shares)
                lam=c*c/W
                L[j]+=lam
                for i in range(2):
                    for k in range(2):
                        slack[i][k]+=lam*a[i]*a[k]
                for i,aa in enumerate(aj):
                    if aa:
                        val=c*c*aa*aa/shares[i]
                        charge[i]+=val
                        T[j][i]+=val
            assert all(charge[i]==ay[i]**2/w[i] for i in range(5))
            assert slack[0][0]>=0 and slack[1][1]>=0 and det(*slack)>=0
            cases+=1
    for j,y in enumerate(Y):
        aj=[abs(dot(y,u)) for u in U]
        assert sum(L[j]*aa*aa/T[j][i] for i,aa in enumerate(aj) if aa)<=1
        t=[v+1 if aa else 0 for aa,v in zip(aj,T[j])]
        p=[L[j]*aa*aa/t[i] if aa else Q(0) for i,aa in enumerate(aj)]
        w=[p0+(1-sum(p))/len(p) for p0 in p]
        assert min(w)>0 and sum(w)==1
        assert all(L[j]*aa*aa/w[i]<=t[i] for i,aa in enumerate(aj))
    print('atom tests',cases,'merged rays',len(Y),'positive recovery passed')

def modules():
    # Uniform-weight feasible test exhibits a strict gap.
    s=Q(33,50)
    assert (1-s)**2<=Q(5,18)*s*s and s*s<Q(4,9)
    lam=Q(4,3)
    assert lam-lam**2/(1+lam*(1-Q(1,4)))==Q(4,9)
    for g in [1,2,5,20]:
        for denom in (10,100,10000):
            eps=Q(1,denom)
            eta=eps/(4*g)
            # Row of active p's in (3) from a scaled pair of charges.
            p=[(1-eta)/3,2*(1-eta)/3]+[Q(0)]*(2*g-2)
            w=[v+eta/(2*g) for v in p]
            assert min(w)>0 and sum(w)==1
            c2=Q(1,36)/w[0]+Q(1,9)/w[1]
            curvature=1+lam*(1-c2)
            assert curvature>0
            # Infimum of the Lagrangian with the actual positive weights.
            lower=g*(lam-lam**2/curvature)
            loss=Q(4*g,9)-lower
            assert 0<=loss<eps
            if denom==100:print('modules',g,'epsilon',eps,'achieved loss',loss)
    print('Exact arithmetic checks passed.')

if __name__=='__main__':
    tests()
    modules()
