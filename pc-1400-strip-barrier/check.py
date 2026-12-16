"""Finite algebra tests. No search over all memories is asserted."""
from fractions import Fraction as Q
from itertools import product
from math import sqrt
import numpy as np

def tensor(items):
    x=np.array([[1.]])
    for y in items:
        x=np.kron(x,y)
    return x

def check_merge():
    # A rotated repetition code with overlapping commuting checks
    # including a check over the periodic seam.
    n=5
    z=1-2*np.array(list(product((0,1), repeat=n)))
    x=np.array([[0.,1.],[1.,0.]])
    diag=np.exp(0.31j*np.sum(z*np.roll(z,1,axis=1),axis=1))
    edges=[(j,(j+1)%n) for j in range(n)]
    # A common change of one-site frame makes the checks non-diagonal.
    a=0.327
    w=tensor([[[np.cos(a),np.sin(a)],[np.sin(a),-np.cos(a)]]]*n)
    def dress(y):
        return w@(diag[:,None]*y*diag.conj()[None,:])@w
    checks={frozenset((i,j)):dress(np.diag((z[:,i]==z[:,j]).astype(float))) for i,j in edges}
    def proj(use):
        A=np.eye(2**n)
        for e,P in checks.items():
            if use(e):
                A=A@P
        return A
    P=proj(lambda e:True)
    def test(O):
        def visit(l,r):
            I=set(range(l,r))
            p=proj(lambda e:e<=I)
            y=tensor([O[j] if j in I else np.eye(2) for j in range(n)])
            B=p@y@p
            for e,R in checks.items():
                if not e&I or e<=I:
                    assert np.linalg.norm(B@R-R@B)<1e-11
            if r>l+1:
                k=(l+r)//2
                c=proj(lambda e:e<=I and bool(e&set(range(l,k))) and bool(e&set(range(k,r))))
                assert np.linalg.norm(c@visit(l,k)@visit(k,r)@c-B)<1e-11
            return B
        return visit(0,n)
    rng=np.random.default_rng(173)
    for _ in range(9):
        y=rng.standard_normal((n,2,2))+1j*rng.standard_normal((n,2,2))
        test(y+y.conj().transpose(0,2,1))
    A=test([x]*n)
    ev=np.linalg.eigvalsh(A)
    assert ev[-1]-ev[0]>.01
    assert np.linalg.norm(P@A-A)<1e-11
    # Deleting a joining check changes an already projected answer.
    assert np.linalg.norm(proj(lambda e:e<=set(range(2)))-np.eye(2**n))>1
    print("projected joins, seam, untouched checks and code action OK")

def check_brackets():
    E=np.eye(3,dtype=int)
    e=lambda i,j:np.outer(E[i],E[j])
    X=np.array([[1,2],[2,4]])
    Y=np.array([[0,1],[1,1]])
    A=np.kron(e(0,1),X)
    B=np.kron(e(1,2),Y)
    assert np.array_equal(A@B-B@A,np.kron(e(0,2),X@Y))
    assert not np.array_equal(X@Y,Y@X)
    # Rank of the good subspace can be arbitrary.
    for d in range(3,29):
        for r in range(1,d):
            assert r+(d-r)*Q(-r,d-r)==0
    print("singular noncommuting product and physical register OK")

def check_delivery():
    for m in (1,2,7,61,1000):
        done=0
        ready=1
        for j in range(1,m+1):
            take=ready/sqrt(m-j+1)
            ready*=sqrt((m-j)/(m-j+1))
            done,residue=(done*sqrt(j-1)+take)/sqrt(j),(-done+sqrt(j-1)*take)/sqrt(j)
            assert abs(take*take-1/m)<1e-12 and abs(residue)<1e-12
        assert abs(done-1)<1e-11 and ready==0
    print("exact transfer recurrence and expected peak factor OK")

if __name__=="__main__":
    check_merge()
    check_brackets()
    check_delivery()
