"""Exact checks of four-rotor cycle integrals by two different contractions."""
from fractions import Fraction as Q
from functools import lru_cache
import json
from math import ceil, comb, factorial, prod
from pathlib import Path


def dimension(n, i):
    return comb(n+i-1, i) - (comb(n+i-3, i-2) if i >= 2 else 0)


def harmonic_eigenvalues(poly, n):
    # Expand each ordinary monomial by repeated multiplication by t in P_i.
    coefficients = [Q(0)] * len(poly)
    row = [Q(1)]
    for degree, c in enumerate(poly):
        for i, entry in enumerate(row):
            coefficients[i] += c * entry
        if degree == len(poly)-1:
            break
        next_row = [Q(0)] * (len(row)+1)
        for i, entry in enumerate(row):
            up = Q(i+n-2, 2*i+n-2)
            next_row[i+1] += up * entry
            if i:
                next_row[i-1] += (1-up) * entry
        row = next_row
    return [a/dimension(n, i) for i, a in enumerate(coefficients)]


def harmonic_integral(polys, n):
    edges = [harmonic_eigenvalues(poly, n) for poly in polys]
    return sum(dimension(n,i)*prod(values) for i, values in enumerate(zip(*edges)))


@lru_cache(maxsize=None)
def pairs(k):
    # Number of pairings of k labelled objects, including the empty pairing.
    return prod(range(1,k,2))


@lru_cache(maxsize=None)
def denominator(n, total_degree):
    return prod(range(n,n+total_degree,2))


def integrate_middle(left, right, n):
    # Fix the two outer unit spins x,y. Integrate the middle spin v by
    # spherical tensor moments. The remaining polynomial is in x dot y.
    polynomial = [Q(0)] * min(len(left),len(right))
    for a, c in enumerate(left):
        if not c:
            continue
        for b, d in enumerate(right):
            if not d or (a+b)%2:
                continue
            unit = c*d/denominator(n, a+b)
            for k in range(a%2,min(a,b)+1,2):
                multiplicity = comb(a,k)*comb(b,k)*factorial(k)*pairs(a-k)*pairs(b-k)
                polynomial[k] += unit*multiplicity
    return polynomial


def direct_integral(polys, n):
    # On a square, opposite unconditioned vertices are independent given x,y.
    left = integrate_middle(polys[0],polys[1],n)
    right = integrate_middle(polys[3],polys[2],n)
    return sum(a*b*Q(pairs(i+j),denominator(n,i+j))
               for i,a in enumerate(left) for j,b in enumerate(right) if (i+j)%2==0)


def interval_product(x,y):
    products = [a*b for a in x for b in y]
    return min(products),max(products)


def decimal_interval(bounds, digits=14):
    scale=10**digits
    a,b=bounds
    low=a.numerator*scale//a.denominator
    high=-((-b.numerator*scale)//b.denominator)
    def display(k):
        return ("-" if k<0 else "") + f"{abs(k)//scale}.{abs(k)%scale:0{digits}d}"
    return f"[{display(low)}, {display(high)}]"


def checked_integral(n, couplings, exponents, order):
    polys=[[Q(0)]*a + [J**j/factorial(j) for j in range(order+1)]
           for J,a in zip(couplings,exponents)]
    transfer = harmonic_integral(polys,n)
    direct = direct_integral(polys,n)
    assert transfer == direct
    # |X_e| <= 1. Telescope the product of edge kernels. The sup-norm
    # remainder on each edge is at most exp(J) J^(m+1)/(m+1)!.
    err = 3**ceil(sum(couplings))*sum(J**(order+1)/factorial(order+1) for J in couplings)
    return transfer-err,transfer+err


def check_square(n, couplings, f, g, order):
    powers=[(0,0,0,0),f,g,tuple(a+b for a,b in zip(f,g))]
    Z,F,G,FG=(checked_integral(n,couplings,v,order) for v in powers)
    assert Z[0]>0
    x=interval_product(FG,Z)
    y=interval_product(F,G)
    result=interval_product((x[0]-y[1],x[1]-y[0]),(1/Z[1]**2,1/Z[0]**2))
    assert result[0]>0
    return result


if __name__ == "__main__":
    # A four-cycle with both groups present at all four vertices.
    for n in (3,5,7):
        zero = check_square(n,(Q(0),)*4,(1,0,1,0),(0,1,0,1),0)
        assert zero == (Q(1,n**3),)*2
        print(f"uncoupled O({n}) square: exact covariance 1/{n**3}")
    bonds=(Q(1),Q(1,2),Q(3,4),Q(2,3))
    for n in (3,5,7):
        interval=check_square(n,bonds,(1,0,3,0),(0,2,0,1),18)
        print(f"interacting O({n}) square: covariance in {decimal_interval(interval)}")
    root=Path(__file__).resolve().parent/"frontier64"
    witness=json.loads((root/"submission"/"witness.json").read_text())
    cycle_order=(0,3,5,2)  # lexicographic pairs 01,12,23,03
    couplings=[Q(*x) for x in witness["couplings"]]
    assert witness["sites"]==4 and all(couplings[i]==0 for i in (1,4))
    def powers(key):
        term,=witness[key]
        assert Q(*term["coefficient"])==1 and all(term["powers"][i]==0 for i in (1,4))
        return tuple(term["powers"][i] for i in cycle_order)
    enclosed=check_square(witness["n"],[couplings[i] for i in cycle_order],powers("f"),powers("g"),10)
    official=json.loads((root/"check_output.txt").read_text())
    def dyadic(row):
        return row["mantissa"]*Q(2)**row["exponent2"]
    bound=official["covariance_interval"]
    assert dyadic(bound["lower"]) <= enclosed[0] <= enclosed[1] <= dyadic(bound["upper"])
    assert official["valid"] and official["milestone"]=="L2" and official["score"]==0
    print(f"Frontier-format O(5) ring example: covariance in {decimal_interval(enclosed)}")
    print("Both independent sphere bounds lie inside the official covariance enclosure.")
    print("Exact equality of transfer and direct sphere contractions for all 28 integrals.")
    print("Interacting enclosures include the Taylor remainder of the Gibbs weights.")
