"""Exact rational checks of individual statements. Run with Python 3.9 or later."""
from fractions import Fraction as F

def defect(lam):
    return (1-lam)*(lam-F(1,2))

def stage1():
    # Projection example. Test both a fixed coordinate and the whole matrix.
    d=512
    v=F(1,d)*(1-F(1,d))
    assert d*v==F(511,512)
    print("rotating projections: coordinate variance",v,"total",d*v)
    # Scalar observable with a hidden excited component.
    phases=[(F(1,16),F(0),F(3,4)),(F(15,16),F(1),F(1,4))]
    mean=lambda f:sum(p*f(z,l) for p,z,l in phases)
    target=defect(phases[0][2])
    mixed=mean(lambda z,l:defect(l))
    assert mixed==-F(11,64) and target==F(1,16)
    variance=mean(lambda z,l:(defect(l)-mixed)**2)
    for t in [0,3,12,48]:
        obs=mean(lambda z,l:defect(l)**2+l**t/16)-mixed**2
        assert obs>=variance
    assert (target-mixed)**2==15*variance
    print("defect: mixed",mixed,"selected",target,"variance",variance)
    # Two reflected probes X and tau_1 X with X the swap. F_ij = f(l) l^(i+j).
    a=lambda k,i,j:mean(lambda z,l:z**k*defect(l)*l**(i+j))
    moment=lambda k:mean(lambda z,l:z**k)
    fil=lambda func:func(0)-2*func(2)+func(4)
    D=fil(moment)
    R=fil(lambda k:moment(k+2))
    assert D==F(1,16) and R==0
    selected=[[fil(lambda k:a(k,i,j))/D for j in range(2)] for i in range(2)]
    assert selected==[[target*F(3,4)**(i+j) for j in range(2)] for i in range(2)]
    print("two probes: mass",D,"radius squared",R/D,"selected matrix *256",
          [[int(256*x) for x in row] for row in selected])
    # Noncentral marker Z=zI+X/4. Reflected positive word has real row (a,b).
    # Append two copies with two gaps. Bound each error using only the current
    # row norm and the centered marker half-time norm, then use |z|<=1.
    cases=[(p,z,l,defect(l),F(1,3)) for p,z,l in phases]
    base=mean(lambda z,l:z**2*defect(l))
    budget=F()
    for k,T in enumerate([4,8],1):
        old=cases
        cases=[(p,z,l,a*z+b*l**T/4,a/4+b*l**T*z) for p,z,l,a,b in old]
        lhs=sum(p*abs(out[3]-a*z) for (p,z,l,a,b),out in zip(old,cases))
        rhs=sum(p*(a*a+b*b) for p,z,l,a,b in old)*mean(lambda z,l:l**(2*T)/16)
        assert lhs**2<=rhs
        budget+=lhs
    assert abs(sum(p*a for p,z,l,a,b in cases)-base)<=budget
    print("noncentral marker: absolute accumulated train error <=",budget)


def mul(a,b):
    c=[F()]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c

def add(a,b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0)
            for i in range(max(len(a),len(b)))]

def cheb(k,affine):
    a,b=[F(1)],affine
    for _ in range(k):
        a,b=b,add([2*x for x in mul(affine,b)],[-x for x in a])
    return a

def integrate(poly,moment):
    return sum(t*moment(j) for j,t in enumerate(poly))

def filters():
    # Uniform radial measure, d=alpha=1. Coefficients in y=z^2.
    moment=lambda j:F(1,2*j+1)
    for k in (4,8,16):
        a=F(1,4)
        g=cheb(k,[(1+a*a)/(1-a*a),-2/(1-a*a)])
        p=[x/g[0] for x in g]
        c=mul(p,p)
        t=cheb(k,[F(1),F(-2)])
        assert t[0]==1
        b=[-x/(2*k*k) for x in t[1:]]
        fe=mul(b,b)
        assert sum(map(abs,c))<=10**(2*k) and sum(map(abs,fe))<=7**(2*k)
        assert fe[0]==c[0]==1
        for w in (c,fe):
            D=integrate(w,moment)
            R=integrate([0]+w,moment)
            # Anchored response f=|z|. Test (4) and (5) on exact moments.
            N=integrate(w,lambda j:F(1,2*j+2))
            assert 0<D<=1 and N*N<=R*D and D-4*R<=F(1,2)
            assert 0<R<D
        print("filters: degree parameter",k,"regular radius^2",R/D)

def lower(k,d,u,regular):
    # For k=1,2,3 the squared Chebyshev nodes are rational.
    A=F(1,2)
    shape={1:[0,1],2:[0,F(1,2),1],3:[0,F(1,4),F(3,4),1]}[k]
    nodes=[u*u+(A*A-u*u)*t for t in shape]
    p=u**d/4
    inner=lambda j:p*F(d,d+2*j)*(u/2)**(2*j)
    coeff=[]
    for i,x in enumerate(nodes):
        l=[F(1)]
        for y in nodes:
            if x!=y:
                l=mul(l,[-y/(x-y),1/(x-y)])
        coeff.append(integrate(l,inner))
    alt=cheb(k,[(A*A+u*u)/(A*A-u*u),-2/(A*A-u*u)])
    mass=sum(map(abs,coeff))
    assert mass==integrate(alt,inner)
    assert all(v*(-1)**i>0 for i,v in enumerate(coeff))
    assert mass+p<1 and (not regular or mass<=2*p)
    if k==2 and d==1 and u==F(1,8):
        assert coeff==[F(32153,864000),-F(3503,432000),F(1853,864000)]
    a=u/8
    lp,lm=F(1,2)+a,F(1,2)-a
    response=lambda l:F(3,2)*l*l-l**3-l/2
    assert response(lp)>0>response(lm)
    assert response(lp)-response(lm)==2*a*(F(1,4)-a*a)
    # X swaps the state, so any string reduces to the sum of gaps
    # spent in the excited level and a marker power. Odd powers cancel.
    for j in range(k+3):
        delta=inner(j)-sum(b*y**j for b,y in zip(coeff,nodes))
        assert (delta==0)==(j<=k)
        for gap in (1,2,3,7,19):
            pair=delta*(lp**gap-lm**gap)
            assert abs(pair)<=2*A**(2*j)
    print("cancellation: m",2*k+1,"d",d,"u",u,"core + exterior",p+mass,
          "defect separation",response(lp)-response(lm))

def raw_strings():
    # A second check. Evaluate matrix products without collecting Z
    # factors first. Use a discrete core at zero and paired radii.
    from itertools import product
    nodes=[F(1,8),F(3,8)]
    p=F(1,32)
    coeff=[p*F(9,8),-p*F(1,8)]
    phases=[(p,F(),1)]
    for z,v in zip(nodes,coeff):
        for sign in (-1,1):
            phases.append((abs(v)/2,sign*z,-1 if v>0 else 1))
    phases.append((1-sum(row[0] for row in phases),F(1,4),0))
    def value(word,variant):
        total=F()
        for w,z,xi in phases:
            a,b=F(1),F()
            lam=F(1,2)+variant*xi*F(1,64)
            for i,c in enumerate(word):
                if i:b*=lam**(1+i%2)
                if c=='X':a,b=b,a
                else:a,b=z*a,z*b
            total+=w*a
        return total
    n=0
    for length in range(1,8):
        for word in product("XZ",repeat=length):
            if word.count('Z')<=3:
                assert value(word,1)==value(word,-1)
                n+=1
    assert value("XZZZZX",1)!=value("XZZZZX",-1)
    print("direct matrix strings matched",n,"boundary failure at four markers detected")


def arcsine():
    # Check (9) without diagonalization. Orthogonality and polynomial
    # division give every root as a compressed eigenvalue.
    from math import comb
    mass=lambda k:F(comb(2*k,k),4**k)
    for s in range(13):
        orth=cheb(s+1,[F(-1),F(2)])
        for j in range(s+1):
            assert sum(c*mass(j+k) for k,c in enumerate(orth))==0
    assert 3-4*mass(1)==1 and 3*mass(1)-4*mass(2)==0
    assert mass(1)==F(1,2) and mass(2)==F(3,8)
    false_signal=3*mass(2)-4*mass(3)
    assert false_signal==-F(1,8) and (1+8*false_signal)/9==0
    print("arcsine: orthogonality degrees 1..13, false zero with target leakage 1/9")

if __name__=="__main__":
    stage1()
    filters()
    for k in (1,2,3):
        for d in (1,2):
            lower(k,d,F(1,32*(2*k+1)),True)
    lower(2,1,F(1,8),False)
    raw_strings()
    arcsine()
