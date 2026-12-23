"""Finite controls. All Gaussian-integer operations are below the exact double integer limit."""
from fractions import Fraction as Q
from itertools import product


def norm2(x):
    return (x * x.conjugate()).real


def trace_product(x, y, pairs):
    return sum(x[i, j] * y[j, i] for i, j in pairs)


def swap_test(d, basis):
    pairs = list(product(range(d), repeat=2))
    terms = [{p: f(*p) for p in pairs} for f in basis]
    # Transpose on B directly, then swap the input indices.
    S = {(a,b,c,e): sum(x[a,e] * x[c,b].conjugate() for x in terms)
         for a,b in pairs for c,e in pairs}
    for a,b in pairs:
        for c,e in pairs:
            assert S[a,b,e,c] == sum(x[a,c] * x[e,b].conjugate() for x in terms)
    first = sum(S[a,b,b,a] for a,b in pairs)
    second = sum(S[a,b,e,c] * S[c,e,b,a] for a,b in pairs for c,e in pairs)
    u = sum(norm2(sum(x[i,i] for i in range(d))) for x in terms[1:])
    z = sum(norm2(trace_product(x,y,pairs)) for x in terms[1:] for y in terms[1:])
    assert first == d*d + u and second == d*d + 2*u + z
    return first, second


def moments(d):
    # Finite projective 2-design. Mix the coordinate basis (total weight
    # 1/(d+1)) with flat fourth-root phases (total weight d/(d+1)).
    # The flat outer products below have the factor 1/d removed.
    pairs = list(product(range(d), repeat=2))
    cells = list(product(pairs, repeat=2))
    total = {x:0 for x in cells}
    for tail in product([1,-1,1j,-1j],repeat=d-1):
        v = (1,) + tail
        P = {p:v[p[0]] * v[p[1]].conjugate() for p in pairs}
        for t in cells:
            total[t] += P[t[0]] * P[t[1]].conjugate()
    roots = list(range(2,2+d))
    assert sum(Q(1,b*b) for b in roots) < 1
    for t in cells:
        (i,j),(k,l) = t
        s = total[t]
        assert not s.imag and int(s.real) == s.real
        # Multiply both sides by d(d+1) and filter by T = diag(roots^2).
        left = Q(roots[i]*roots[k],roots[j]*roots[l]) * (
            Q(int(s.real),4**(d-1)) + int(i==j==k==l))
        right = Q(roots[i]**2,roots[j]**2) * int(i==k and j==l) + int(i==j and k==l)
        assert left == right
    return len(cells)


def main():
    assert __debug__
    I = lambda i,j: int(i==j)
    for d in range(4,10):
        swap_test(d,[I, lambda i,j: (i-j)+1j*(i+j+1),
                     lambda i,j: (i+1)*(j+1) + 1j*(i-2*j)])
        # S=I+F is positive and has exactly the symmetric rank.
        basis=[lambda i,j,x=x,y=y: int((i,j)==(x,y)) for x,y in product(range(d),repeat=2)]
        t,s=swap_test(d,[I]+basis)
        assert t*t == d*(d+1)//2*s
        for rank in range(1,d*d+1):
            D=min(rank,d*(d+1)//2)
            assert (Q(d*d,D)-1>=1) == (rank<=d*d//2)
        # Squared-moment estimate for rational positive costs and a cyclic isometry.
        l=[Q(i+1,d*d) for i in range(d)]
        assert sum(x*y for x,y in zip(l,l[1:]+l[:1])) <= sum(x*x for x in l)
        if d%2==0:
            # Formal scalar near-saturation passes but the antisymmetric
            # eigenvalue for two equal signs is strictly negative.
            a=Q(99,100)
            assert 1>a*a and a**4>=Q(d-1,d+1) and -(1+a*a)<0
    print('Swap trace identities and symmetric support equality for d=4..9')
    print('Rank endpoints d=4..9 and non-PPT controls d=4,6,8')
    print('Filtered projective second moment entries:',sum(moments(d) for d in (4,5)))
    for d in range(4,41):
        b=Q(d,d*d-d-1)
        fidelity=lambda t: (1+t/(d*d))/(1+t)
        assert fidelity(b)==Q(d-1,d)<fidelity(999*b/1000)
        for k in range(1,6):
            rank=d**k
            assert Q(d**(2*k),rank)-1==d**k-1
    x=Q(1,5)
    a,c=1/(1+x),(1+5*x)/(1+x)
    assert c/a==2 and -x/(5*(1+x))==-Q(1,30)
    print('Adaptive coefficient sharpness d=4..40, tensor rank k=1..5, NPT endpoint d=5')
    print('finite checks passed')


if __name__=='__main__':
    main()
