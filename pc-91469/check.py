"""Finite exact consistency checks for the proof. No numerical Bessel roots needed."""
from fractions import Fraction as Q
from math import comb

def row(n,tot,f):
    p=[comb(n,i)**2 for i in range(n+1)]
    h=[Q(0)]
    for i in range(n):
        h.append(h[i]-Q(f[i],p[i]*(n-i)**2))
    shift=(tot-sum(a*b for a,b in zip(h,p)))/sum(p)
    a=[(v+shift)*w for v,w in zip(h,p)]
    assert sum(a)==tot
    assert all((n-i)**2*a[i]-(i+1)**2*a[i+1]==f[i] for i in range(n))
    return a

def vinv(x,n):
    assert x[0]==1
    y=[Q(1)]
    for j in range(1,n+1):
        y.append(-sum(x[i]*y[j-i] for i in range(1,j+1)))
    return y
def mul(x,y,n):
    return [sum(x[i]*y[j-i] for i in range(j+1)) for j in range(n+1)]
def prim(x,n):
    return [Q(0)]+[x[i]/(i+1) for i in range(n)]
def kernel(v,n):
    a=[]
    for j in range(n+1):
        f=[sum(v[j-1-k]*a[k][i] for k in range(i,j)) for i in range(j)]
        a.append(row(j,v[j]/(2*j+1),f))
    return a
def apply(a,x,n):
    y=x[:n+1]
    for i in range(n):
        for h,c in enumerate(a[i]):
            for e in range(n-i):
                y[i+e+1]+=c*x[e]/(h+e+1)
    return y
def sol(v,e,n):
    y=[Q(1)]
    for j in range(n):
        y.append((sum(v[i]*y[j-i] for i in range(j+1))-e*y[j])/(j+1)**2)
    return y

def main():
    # l^1 bound on the solutions to the zero-mean unit difference problems.
    count=0
    for n in range(1,33):
        for i in range(n):
            a=row(n,Q(0),[int(i==j) for j in range(n)])
            assert sum(map(abs,a))<=Q(8,n+1)
            count+=1
    print('unit right hand sides for homogeneous kernel equations:',count)
    n=16
    trials=0
    for r in range(1,7):
        v=[Q(((-3)**i)*(r+i),i+1) for i in range(n+1)]
        a=kernel(v,n)
        for e in (0,1,-4,Q(7,11)):
            u=sol([Q(0)]*(n+1),e,n)
            assert apply(a,u,n)==sol(v,e,n)
            trials+=1
    print('transformed regular solutions through degree',n,':',trials)
    # A one-column signed Gram model. These identities are formal at the tip
    # for any base spectral parameter, even without the Dirichlet condition.
    for e in (1,4,9):
        phi=sol([Q(0)]*(n+1),e,n)
        g=prim(phi,n)
        for tau in [Q(-5,8),Q(2,9),Q(1)]:
            det=[tau*z for z in prim(mul(phi,phi,n),n)]
            det[0]+=1
            inv=vinv(det,n)
            assert mul(inv,det,n)==[1]+[0]*n
            b=[-tau*z for z in mul(mul(phi,inv,n),g,n)]
            b[0]+=1
            mass=[-tau*z for z in mul(mul(g,inv,n),g,n)]
            mass[1]+=1
            assert mass==prim(mul(b,b,n),n)
            diag=[-tau*z for z in mul(mul(phi,inv,n),phi,n)]
            potential=[(2*j+1)*d for j,d in enumerate(diag)]
            assert b==sol(potential,0,n)
            assert apply(kernel(potential,n),[Q(1)]+[Q(0)]*n,n)==b
    print('rank-one Gram, diagonal, mass and zero-energy tests: 9')
    for h in range(2,1001):
        assert (4*h)%(2*h-1) and (4*h)%(2*h+1)
    assert [h for h in range(1,2000) if 2*h%(h+2)==0]==[2]
    assert [h for h in range(3,2000,2) if h%(h-2)==0]==[3]
    print('sample branch-order exclusions and integer multiplicity tests: PASS')
    print('Finite consistency checks only. The unrestricted analytic argument is in proof.md.')

if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    main()
