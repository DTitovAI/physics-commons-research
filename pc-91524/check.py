"""Finite checks for PC-91524. Python 3.10+ and NumPy. No data files."""
from fractions import Fraction as Q
from itertools import product
from math import comb, prod
from functools import lru_cache
import numpy as np

def exact_examples():
    # Inverting the two-by-two block, followed by four uncoupled directions.
    a, b, r = Q(4), Q(2), Q(1)
    inv00, inv11 = b/(a*b-r), a/(a*b-r)
    trace_inv = inv11+1/b+3*Q(1,3)
    assert (inv00,trace_inv)==(Q(2,7),Q(29,14))
    assert (1/(3*inv00),a/3,5/(2*trace_inv),Q(13,10))==(
        Q(7,6),Q(4,3),Q(35,29),Q(13,10))
    u2 = Q(1,50)
    twice = Q(2,5)  # 2 sqrt(2) U
    assert twice**2==8*u2
    lo=1-u2/(5*(3-twice))
    hi=1-u2/(5*(3+twice)+u2)
    reuss=5/(4+1/(1-u2))
    assert reuss<lo<=hi<1
    assert (reuss,lo,hi)==(Q(245,246),Q(649,650),Q(850,851))
    print("Trace benchmark: 35/29 to 13/10. Coupled example, doubled shear:",lo,hi)

def projection():
    # Harmonic symmetric fourth tensor, n = third axis. Free components have
    # at most one third-axis index. Compare Gram matrices by exact congruence.
    free=[(a,4-c-a,c) for c in (0,1) for a in range(5-c)]
    @lru_cache(None)
    def row(a,b,c):
        if c<2:
            return tuple(int(v==(a,b,c)) for v in free)
        return tuple(-x-y for x,y in zip(row(a+2,b,c-2),row(a,b+2,c-2)))
    mat=[[Q(0) for _ in free] for _ in free]
    for indices in product(range(3),repeat=4):
        v=row(*(indices.count(i) for i in range(3)))
        for i,j in product(range(9),repeat=2):
            mat[i][j]+=(5*(2 not in indices[:2])-1)*v[i]*v[j]
    rk=0
    for i in range(9):
        pivot=mat[i][i]
        assert pivot>=0
        if pivot==0:
            assert not any(mat[i][i:])
        else:
            rk+=1
            for j,k in product(range(i+1,9),repeat=2):
                mat[j][k]-=mat[i][k]*mat[j][i]/pivot
    assert rk==8
    print("5 times transverse Gram minus full Gram: PSD, rank 8 of 9 (rational)")

def sphere(a):
    return Q(prod(prod(range(1,2*j,2)) for j in a),
             prod(4+2*s for s in range(sum(a))))

def moments():
    # For z=(1+R33)/2 the quaternion table should give uniform [0,1].
    def zm(j):
        return sum(comb(j,i)*sphere([i,0,0,j-i]) for i in range(j+1))
    for k in range(1,10):
        assert zm(k)==Q(1,k+1)
        atoms=[comb(k,i)*sum(comb(k-i,r)*(-1)**r*zm(i+r)
                              for r in range(k-i+1)) for i in range(k+1)]
        assert atoms==[Q(1,k+1)]*(k+1)
        for p in (1,2,3):
            score=sum(sum(atoms[j:])**p for j in range(1,k+1))/k
            brute=Q(sum(min(idx) for idx in product(range(k+1),repeat=p)),
                     k*(k+1)**p)
            assert score==brute
    # CT for the cost c^2*(sqrt(2) cos)^2 plus uniform t,
    # rescaled to m=(c^2+t)/2. Test the integrated power on an interval.
    assert Q(2*2,4)==1
    for p in range(1,10):
        power=sum(Q(comb(p,i)*comb(i,j)*(-1)**i,2**i*(2*j+1)*(i-j+1))
                  for i in range(p+1) for j in range(i+1))
        direct=sum(Q(comb(p+1,j)*(-1)**j*(2**(p+1-j)-1),
                     (2*j+1)*2**p*(p+1)) for j in range(p+2))
        assert power==direct>0
    print("Quaternion and survival moments: 27 tests. Reduced ball power: 9 exact tests")

I=np.eye(3)
basis=np.array([I/np.sqrt(3),np.diag([-1.,-1.,2.])/np.sqrt(6),
                np.diag([1.,-1.,0.])/np.sqrt(2)]+[
                (np.outer(I[i],I[j])+np.outer(I[j],I[i]))/np.sqrt(2)
                for i,j in [(0,1),(0,2),(1,2)]])
def rot(i):
    k=I[i]
    h=np.sqrt(.5)
    # cross product with k
    R=h*I+(1-h)*np.outer(k,k)+h*np.cross(k,I).T
    return np.einsum('aij,bij->ab',basis,R@basis@R.T)

def cubic(a,x,y):
    return np.diag([a,x,x,y,y,y])

def lam(A,B,i,t):
    V=basis@I[i]
    J=(A-B)@V
    return (1-t)*A+t*B-t*(1-t)*J@np.linalg.solve(V.T@(t*A+(1-t)*B)@V,J.T)

def step(C,t,ideal):
    tiles=[]
    for i in range(3):
        W=rot(i)
        B=W@C@W.T
        if ideal:
            assert np.linalg.norm((C-B)@(basis@I[i]))<1e-12
        tiles.append(lam(C,B,i,t))
    return lam(lam(*tiles[:2],2,.5),tiles[2],2,1/3),sum(tiles)/3

def cubic_tests():
    count=0
    for a,x0,y0 in [(72/17,23/8,11/4),(1.,3.,2.),(3.,1.,4.),(5.,2.,2.)]:
        m=min(a,x0,y0)
        for l in (2,4,8,16):
            t=1/l
            C=cubic(a,x0,y0)
            x,y=x0,y0
            factor=1.
            for i in range(l*l):
                _,avg=step(cubic(a,x,y),t,True)
                C,_=step(C,t,False)
                factor/=1+4*t*t*(x-y)**2/m**2
                x,y=x-t*(x-y)/2,y+t*(x-y)/3
                target=cubic(a,x,y)
                assert np.linalg.norm(target-avg)<1e-12
                assert abs(2*x+3*y-2*x0-3*y0)<1e-11
                assert np.linalg.eigvalsh(target-C).min()>-2e-10
                assert np.linalg.eigvalsh(C-factor*target).min()>-2e-10
                count+=1
    print("Full 6 by 6 laminate order tests, including both split signs:",count)

if __name__=='__main__':
    exact_examples()
    projection()
    moments()
    cubic_tests()
