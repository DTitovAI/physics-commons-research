"""Exact local algebra checks, not a verification of the PDE argument."""
from fractions import Fraction as F

def det(u, v):
    return u[0]*v[1]-u[1]*v[0]

def mul(A, x):
    return tuple(r[0]*x[0]+r[1]*x[1] for r in A)

def dot(u, v):
    return u[0]*v[0]+u[1]*v[1]

def run():
    count = 0
    for m in range(-10, 11):
        s = 1 + F(m, 1000)
        for j in range(-18, 19):
            b = F(j, 200)
            a = 2*(s*s-1-9*b*b/16)
            R = 1+a/2
            A = ((b/2, R), (F(1), -b))
            H = ((F(1), b/2), (b/2, R-3*b*b/4))
            assert det(*H) > 0
            # eta = a^2/2 + (1+a/2)b^2/2 - b^4/16
            # q = (a+a^2/2)b - (1+a/2)b^3/4 + b^5/20
            d = (a+b*b/4, R*b-b**3/4)
            assert dot(d, (b/2,1)) == (1+a)*b-b**3/8
            assert dot(d, (R,-b)) == a+a*a/2-3*R*b*b/4+b**4/4
            L = (-b/4-s, -b/4+s)
            r = [(x+b, F(1)) for x in L]
            assert dot(r[0], mul(H, r[1])) == 0
            cols = [(u,-v) for u,v in r]
            for i, (u, v) in enumerate(r):
                l = L[i]
                sig = 2*i-1
                assert mul(A, (u,v)) == (l*u,l*v)
                speed = sig*u/(4*s)-F(1,4)+sig*9*b/(16*s)
                assert speed == sig*3*b/(4*s)
                assert 1+speed > 0
                assert speed == det(cols[i], r[1-i])/det(r[i], r[1-i])
                B = (F(-sig), F(1))
                target = tuple((x-l*y)/2 for x,y in zip(mul(A,B),B))
                assert det(target, r[1-i]) == 0 and target[1] != 0
                opposite = det(cols[i],target)/det(cols[i],cols[1-i])
                assert (opposite != 0) == (j != 0)
                count += 1
    print("Exact signed eigenline and flux checks:",count)
    print("Opposite coefficient vanishes precisely on b=0 in the sample.")
    print("Both strict hyperbolicity and positivity checked with rational arithmetic.")
    print("Checks concern the identities and sampled parameters only.")

if __name__ == "__main__":
    run()
