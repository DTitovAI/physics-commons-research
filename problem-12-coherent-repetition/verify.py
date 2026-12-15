"""Exact arithmetic for the endpoint, the polynomial inequalities and two finite inputs."""
from fractions import Fraction as Q
from math import comb, factorial, isqrt


def cubic(b):
    return b**3 + b**2 + b - 1


def bernstein(f, lo, hi, n=6):
    """Solve for degree-n Bernstein coefficients by rational interpolation."""
    rows = []
    for i in range(n + 1):
        t = Q(i, n)
        rows.append([comb(n,j)*t**j*(1-t)**(n-j) for j in range(n+1)]
                    + [f(lo + (hi-lo)*t)])
    for col in range(n + 1):
        pivot = rows[col][col]
        assert pivot
        rows[col] = [x/pivot for x in rows[col]]
        for i in range(n+1):
            if i != col:
                rows[i] = [x-rows[i][col]*y for x,y in zip(rows[i], rows[col])]
    return [row[-1] for row in rows]


def corners(b, tp):
    A = (1+b)**2/4 if tp else b
    D = A-b*b
    L = (1-b)*(1+b-2*A)
    # Conservative d_* only in corners other than the critical one
    d = Q(839,1000) if tp else Q(4,5)
    h0 = (1-b*b)*(1-2*A)+L*d
    return (h0 + D*((6*b*b-A)/5-Q(5,7)*L),
            h0 + A*(A-2*b*b+2*b-1)-Q(5,7)*L*D,
            h0 + b*(1-b)*(2*A-b*b-b))


def rootsandbounds():
    assert cubic(Q('0.54368901269207636')) < 0 < cubic(Q('0.54368901269207637'))
    assert Q('0.77459666924148337')**2 < Q(3,5) < Q('0.77459666924148338')**2
    assert 1-Q('0.5437')**2 > Q('0.839')**2
    # Bernoulli log-cosh estimate
    assert sum(Q(11,5)**i/factorial(i) for i in range(12)) > 9
    t = Q(11,10)**2
    assert t/(8*(3+t)**2*Q(2,5)**3) < Q(3,20)
    for tp in (False, True):
        lo,hi = (Q(1,3),Q('0.5437')) if tp else (Q(1,2),Q(3,5))
        mins = [min(bernstein(lambda b: corners(b,tp)[j],lo,hi)) for j in range(3)]
        assert min(mins) > Q(1,100)
        print('two-Pauli' if tp else 'BB84', 'corner minima, floored in millionths:',
              [int(x*10**6) for x in mins])


def example(tp, q):
    # Bloch vectors (+/- 2m/(m^2+1),0,(m^2-1)/(m^2+1))
    m = 2000
    v = Q(2*m,m*m+1)**2
    a = 1-2*q
    A = a*a
    b = 1-4*q if tp else A
    g2 = 1-b*b-(A-b*b)*v
    den = 10**40
    top = Q(isqrt((g2*den**2).__floor__())+1,den)
    assert 0 < g2 < top**2
    L = (1-b)*(1+b-2*A)
    assert L >= 0
    U = (1-b*b)*(1-2*A)+L*top+v*A*(A-2*b*b+2*b-1)
    assert U < 0
    advantage = -v*U/(g2*(1+top))
    assert advantage > Q(5,10**15)
    n = 10**16
    # exp(n*advantage)>4*(n+1)
    assert sum(Q(50)**j/factorial(j) for j in range(35)) > 4*(n+1)
    print('two-Pauli' if tp else 'BB84', 'q =',q,
          'environment minus receiver affinity >', int(advantage*10**18), '* 10^-18',
          'n =', n)


if __name__ == '__main__':
    rootsandbounds()
    example(False, Q('0.11270166'))
    example(True, Q('0.11407774'))
