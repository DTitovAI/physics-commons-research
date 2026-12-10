"""Compare the local tests with matrices on the entire physical Hilbert space."""

from itertools import combinations_with_replacement, product
import json
import sympy as s
from factors import solve_factors
from verify import energy_space
from all_factors import all_annihilators_factor


def embed(n,d,start,k,a):
    words=list(product(range(d),repeat=n))
    encoded={w:i for i,w in enumerate(words)}
    local=list(product(range(d),repeat=k))
    indices=tuple((start+j)%n for j in range(k))
    result=s.zeros(len(words))
    for col,w in enumerate(words):
        local_col=local.index(tuple(w[j] for j in indices))
        for local_row,new in enumerate(local):
            element=a[local_row,local_col]
            if element:
                z=list(w)
                for j,b in zip(indices,new):
                    z[j]=b
                result[encoded[tuple(z)],col]+=element
    return result


def energy_test(n,d,r,selection):
    words=list(product(range(d),repeat=n))
    states=[s.Matrix([int(tuple(w.count(a) for a in range(d))==q) for w in words])
            for q in selection]
    cols=[]
    for j in range(n):
        for a,b in combinations_with_replacement(range(d**r),2):
            h=s.zeros(d**r)
            h[a,b]=h[b,a]=1
            op=embed(n,d,j,r,h)
            cols.append(s.Matrix.vstack(*(op*v for v in states)))
    image=s.Matrix.hstack(*cols)
    desired=s.diag(*states)
    def rank(matrix):
        return matrix.to_DM().rank()
    quantum_dim=len(states)+rank(image)-rank(image.row_join(desired))
    energies,_=energy_space(selection,r)
    assert rank(energies)==quantum_dim
    assert rank(image.row_join(desired*energies))==rank(image)
    return quantum_dim


def right_test():
    n=4
    target=[(2,2)]
    centered=s.diag(-s.Rational(1,2),s.Rational(1,2))
    remainder=[(j,1,centered) for j in range(n)]
    positive, empty=solve_factors(n,2,target,2,remainder)
    assert positive==1 and empty==[]
    # A non-Hermitian local term supported across the periodic seam.
    a=s.zeros(4)
    a[0,1],a[0,2]=1,-1
    good=[(n-1,2,a),(0,2,a.H*a)]
    zero,factors=solve_factors(n,2,target,2,good)
    assert zero==0
    def matrix(terms):
        return sum((embed(n,2,j,k,h) for j,k,h in terms),s.zeros(2**n))
    assert matrix(good)==matrix(factors)
    # Also compare a nonzero remainder to a direct full-Hilbert-space projection.
    state=s.Matrix([int(sum(w)==2) for w in product(range(2),repeat=n)])
    assert matrix(remainder)*state==s.zeros(2**n,1)
    assert matrix(remainder).norm()**2/2**n==positive
    no_constraints, free_factors=solve_factors(2,2,[],1,[(0,1,centered)])
    assert no_constraints==0 and sum(
        (embed(2,2,j,k,h) for j,k,h in free_factors),s.zeros(4)
    )==embed(2,2,0,1,centered)
    return {"centered_number_squared_residual":str(positive),"seam_factorization_residual":"0",
            "reconstructed_operator_exact":True}


def all_test():
    results=[]
    for target,k,expected in [((3,0),1,True),((2,1),1,False),((2,1),2,False)]:
        ok, counterexample, residual=all_annihilators_factor(3,2,[target],1,k)
        assert ok==expected
        if not ok:
            state=s.Matrix([int(sum(w)==target[1]) for w in product(range(2),repeat=3)])
            operator=sum((embed(3,2,j,r,a) for j,r,a in counterexample),s.zeros(8))
            assert operator!=s.zeros(8) and operator*state==s.zeros(8,1) and residual>0
        results.append({"target":list(target),"range":1,"trial":k,"all_factorize":ok})
    return results


if __name__=="__main__":
    cross_face=[(3,0,0),(0,3,0),(0,0,3),(2,1,0),(2,0,1),(1,2,0),
                (0,2,1),(1,0,2),(0,1,2)]
    dims=[energy_test(4,2,2,[(4,0),(3,1),(0,4)]),
          energy_test(4,2,2,[(a,4-a) for a in range(5)]),
          energy_test(3,3,2,cross_face)]
    assert dims==[3,2,6]
    print(json.dumps({"independent_quantum_energy_dimensions":dims,"factor_tests":right_test(),
                      "all_operator_tests":all_test()},indent=2))
