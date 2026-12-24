"""Exact and floating arithmetic controls for proof.md. No Yang--Mills data."""
from fractions import Fraction as Q
from itertools import product
from math import log1p,log,expm1,exp,sqrt

assert 2+2*Q(16,15)**2/16 < Q(9,4)
assert Q(9,4)**3/676 < Q(1,16)
assert Q(16,15)*Q(9,4)**3 < 13
assert 4*13**2*Q(64,63) < 687
assert 1+16*sum(Q(2**(4-j),2**j) for j in (1,2,3))==85

# Four independent systems of Ising chains, one per coordinate.
# Distinct transverse lines are independent. P has eigenvalues 1,u.
def pressure(x,u):
    return sum(log1p(u**n)/n for n in x)
def mark(n,d,u):
    return (u**d+u**(n-d))/(1+u**n)

def small(s,u):
    # Translation of the original pair to 1,3. Reflection to -1,-3.
    chain=[]
    for a,b,c,d in product((-1,1),repeat=4):
        p=Q(1)
        for i,j,w in [(a,b,2),(b,c,s-6),(c,d,2),(d,a,2)]:
            p*=(1+i*j*u**w)/2
        chain.append(((a,b,c,d),p/(1+u**s)))
    assert sum(p for _,p in chain)==1
    mean=pair=Q(0)
    for v,p in chain:
        for z,q in chain:
            a,b,c,d=[x-y for x,y in zip(v,z)]
            mean+=p*q*Q(a*b,2)
            pair+=p*q*Q(a*b*c*d,4)
    assert mean==mark(s,2,u)
    c=pair-mean**2
    assert c>=0
    # Eight independent transverse lines, each carrying the reflected pair.
    return mean,c,max(1,(1+c)**8-1)
def test(s,t,u):
    k=1
    while 2*k*s<=t:k*=2
    x=[(k*s,)*j+(t,)*(4-j) for j in range(5)]
    V=[(k*s)**j*t**(4-j) for j in range(5)]
    f=[pressure(v,u) for v in x]
    sf=pressure((s,)*4,u)
    H=s**4*(sf-f[0])+16*(1-s/(2*t))*sum(V[j]*(f[j]-f[0])/(2*k)**j for j in range(1,4))
    ds=s**3*(2*log1p(u**(s//2))-log1p(u**s))
    mean,c,B=small(s,u)
    delta=mark(t,2,u)-mean
    assert H>=-1e-10
    if ds<=1/676:
        fk=pressure((k*s,)*4,u)
        assert (k*s)**4*fk<=687*ds**2/k**2+1e-16
        D=85*687*2*ds**2
        assert 2*H<=D+1e-15
        bound=exp(D)*sqrt(float(B)*(-expm1(-D)))/8
        assert abs(delta)<=bound
    else:bound=None
    for z in (Q(-3),Q(-1),Q(-1,32),Q(1,5),Q(1),Q(9)):
        a=1+z*delta
        if a:
            assert 16*log(abs(a))<=2*H+8*log1p(z*z*c)+2e-13
    return ds,H,float(abs(delta)),bound

if __name__=='__main__':
    count=seed=0
    for s,u in ((16,Q(1,10)),(24,Q(1,5)),(40,Q(1,3)),(8,Q(2,3)),(12,Q(3,4)),(16,Q(1,2))):
        for t in sorted(set([s,s+1,2*s-1,2*s,2*s+1,3*s,4*s-1,9*s+3,127*s+1,1024*s+7])):
            d,H,e,b=test(s,t,u)
            count+=1
            seed+=int(b is not None)
            if s==16 and t==31 and u==Q(1,10):print('s=16 t=31 u=1/10',d,H,e,b)
    print('4D chain comparisons',count,'small seed',seed,'inequalities',6*count)
    assert seed>=20
    # Check Hölder for a nonsymmetric signed slab, entirely in rationals.
    A=((Q(-3,4),Q(1,5)),(Q(-1,7),Q(9,5)))
    def mul(M,N):return tuple(tuple(sum(M[i][h]*N[h][j] for h in range(2)) for j in range(2)) for i in range(2))
    def tr(M):return M[0][0]+M[1][1]
    def pw(M,k):
        if k==1:return M
        if k%2:return mul(M,pw(M,k-1))
        W=pw(M,k//2)
        return mul(W,W)
    AAT=mul(A,tuple(zip(*A)))
    assert tr(AAT)>tr(mul(A,A))
    for n in [8,9,15,16,21,31,32,47,63,64,91]:
        k=1
        while 16*k<=n:k*=2
        v=Q(2,3)
        # Holder after bounding the fractional empty trace by its length-n norm.
        assert abs(A[0][0]+A[1][1]*v**(n-4))**(2*k*n)<=tr(pw(AAT,k))**n*(1+v**n)**(2*k*(n-4))
        assert tr(pw(AAT,k))<=tr(AAT)**k
    print('11 exact signed slab checks passed')
