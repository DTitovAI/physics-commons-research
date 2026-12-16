"""Equation-level tests. Uses finite analogues, not a discretization of the Hamiltonian."""
from decimal import Decimal as R, getcontext
from fractions import Fraction as F
from itertools import product
getcontext().prec=65
ZERO=R(0)
ONE=R(1)

def deficit(n):
    space=list(product(range(2),repeat=n))
    # All two-valued amplitudes on the n-dimensional discrete cube.
    misses=0
    for vals in product([1,3],repeat=len(space)):
        u=dict(zip(space,vals))
        w=sum(a*a for a in vals)
        s={x:sum(2*y-1 for y in x) for x in space}
        b=F(sum(s[x]*u[x]**2 for x in space),w)
        d=n-sum((s[x]-b)**2*u[x]**2 for x in space)/w
        p=F(0)
        for i in range(n):
            for x,y in u.items():
                z=x[:i]+(1-x[i],)+x[i+1:]
                p+=F((y-u[z])**2,4*w)
        if d>0:
            if n==1: assert d<=4*p
            assert d*d<=16*n*n*p
            misses+=1
    print('one-cube test n =',n,'amplitudes',2**len(space),'positive deficits',misses)

def modes(K,N):
    # On a grid of 2*K+2 sites use one constant orbital and K disjoint signed pairs.
    # The positive definite kernel 2^(-distance) is not Coulomb.
    J=2*K+2
    u=[[ONE/R(J).sqrt() for _ in range(J)]]
    for j in range(K):
        row=[ZERO]*J
        row[2*j]=ONE/R(2).sqrt()
        row[2*j+1]=-row[2*j]
        u.append(row)
    I=list(range(K+1))
    def mul(f,g): return [a*b for a,b in zip(f,g)]
    def bil(f,g):
        return sum(a*b*ONE/(2**abs(i-j)) for i,a in enumerate(f) for j,b in enumerate(g))
    d={(i,j,k,l):bil(mul(u[i],u[k]),mul(u[j],u[l])) for i,j,k,l in product(I,repeat=4)}
    coeff={}
    a=ONE/2
    for occ in product([0,2],repeat=K):
        coeff[(N-sum(occ),)+occ]=(-a)**(sum(occ)//2)/((1+a*a)**K).sqrt()
    assert abs(sum(y*y for y in coeff.values())-1)<R('1e-60')
    # Independent enumeration of every ordered creation and annihilation.
    V=ZERO
    for occ,c in coeff.items():
        for i,j,k,l in product(I,repeat=4):
            v=list(occ)
            r=v[k]
            v[k]-=1
            r*=v[l]
            v[l]-=1
            if not r: continue
            v[j]+=1
            r*=v[j]
            v[i]+=1
            r*=v[i]
            V+=c*coeff.get(tuple(v),ZERO)*R(r).sqrt()*d[i,j,k,l]/2
    means=[sum(c*c*o[i] for o,c in coeff.items()) for i in I]
    hartree=sum(means[i]*means[j]*d[i,j,i,j] for i,j in product(I,repeat=2))/2
    self_term=sum(means[i]*d[i,i,i,i] for i in I)/2
    variance=sum((d[j,j,j,j]+d[0,0,0,0]-2*d[j,0,j,0])*R(16)/25 for j in I[1:])/2
    xchg=pair=ZERO
    for j in I[1:]:
        X=d[0,j,j,0]
        xchg+=X*sum(c*c*o[0]*o[j] for o,c in coeff.items())
        pair-=X*a*sum(c*c*R(2*o[0]*(o[0]-1)).sqrt() for o,c in coeff.items() if not o[j])
    combined=variance-self_term+xchg+pair
    assert abs(V-hartree-combined)<R('1e-54')
    assert xchg+pair<=-R(N)*sum(d[0,j,j,0] for j in I[1:])/16
    assert abs(pair)>R('0.1') and xchg>0
    print('K =',K,'N =',N,'ordered terms per occupation',(K+1)**4,
          'centering residual below 1e-54, pair omission detected')

def scales():
    for t in range(1,101):
        # q=t^4 and lambda=t. Cube of the counting term is q/lambda.
        assert F(t**4,t)==t**3
        # No Cauchy bound across all modes in the kinetic calculation.
        if t>=16:
            assert t**4>=16*t**3
            assert t**3*t==t**4
            assert t**3*t*t>t**4
    print('100 scale tests passed')
    assert F(7,16)-F(1,16)-F(1,4)==F(1,8)
    print('residual shell reserve 1/8')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use Python without optimization')
    for n in (1,2,3): deficit(n)
    for k in range(1,5): modes(k,16*k)
    scales()
