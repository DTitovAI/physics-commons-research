"""Exact local pattern generator and finite checks for PC-91162.
Python 3.9+. The example is deliberately small. No full mesh is evaluated.
"""
from fractions import Fraction as Q
from itertools import combinations, product


def vertices(rows, n):
    """Vertices for rows a.x <= b, all entries rational."""
    found = set()
    for ids in combinations(range(len(rows)), n):
        aug = [list(map(Q, rows[i])) for i in ids]
        for j in range(n):
            u = next((i for i in range(j, n) if aug[i][j]), None)
            if u is None:
                break
            aug[u], aug[j] = aug[j], aug[u]
            aug[j] = [v / aug[j][j] for v in aug[j]]
            for i in range(n):
                if i != j and aug[i][j]:
                    aug[i] = [a-aug[i][j]*b for a,b in zip(aug[i],aug[j])]
        else:
            x = tuple(r[-1] for r in aug)
            if x not in found and all(sum(a*b for a,b in zip(row,x)) <= row[-1] for row in rows):
                found.add(x)
                yield x


def pattern(w, sides, L, q, aim, tangent, gamma):
    """w in chronological order. True means the earlier ray lies above in s."""
    m = len(w)
    assert len(sides) == m*(m-1)//2
    rows = []
    def add(coefs,b):
        rows.append([coefs.get(i,0) for i in range(4*m)]+[b])
    for i in range(m):
        j = 4*i
        add({j:-1},0)
        add({j+1:1},L)
        add({j:1,j+1:-1},-q)
        for h in (j+2,j+3):
            add({h:-1},0)
            add({h:1},aim)
    for (i,p),side in zip(combinations(range(m),2),sides):
        sign = -1 if side else 1
        for d in (0,1):
            add({4*i+d:sign,4*i+2+d:sign*tangent*(w[p]-w[i]),
                 4*p+int(side):-sign},gamma)
    return rows


def ok(rows,x):
    return all(sum(a*b for a,b in zip(row,x)) <= row[-1] for row in rows)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without optimization")
    q = Q(1,10)
    # Synthetic one-label polytope, two controls at their independent extremes.
    one = pattern([Q(1,2)],[],1,q,2,Q(4,5),0)
    choices = list(vertices(one,4))
    assert len(choices)==12
    assert max(x[1]-x[0] for x in choices)==1
    assert min(x[1]-x[0] for x in choices)==q
    # Master constraints on a toy one-bin allocation of width one.
    master = [[1,1,1],[-1,0,0],[0,-1,0],[0,1,1],[0,-1,-Q(3,4)]]
    assert min(2*x+y for x,y in vertices(master,2))==Q(3,4)
    rows = pattern([Q(1,2),Q(1)],[True],1,q,2,Q(4,5),0)
    x = [q,3*q,1,1,2*q,5*q,0,0]
    assert ok(rows,x)
    for t in range(101):
        z = Q(t,100)
        assert (1-z)*(x[0]+Q(2,5)*x[2])+z*(x[1]+Q(2,5)*x[3]) >= x[5]
    # Both controls matter. Suppressing one can break (4).
    for j in [2,3]:
        bad = x[:]
        bad[j] = 0
        assert not ok(rows,bad)
    assert not ok(pattern([1,1],[True],1,q,2,Q(4,5),0),x)
    print("Local vertices 12. Two endpoint controls, ties and toy allocation passed.")
    count = 0
    for k,A in product([100,101,200,1000,10**6],[2,11,10**6]):
        q = Q(1,k)
        h = q*q/(1000*A)
        L = 100*A*k
        e, gamma = q*q, 50*A*h
        beta,theta = 1-q,1-5*q
        assert q>2*e and beta*(e-gamma)>25*A*h
        assert theta*(1+2*q)<1 and theta*(beta+Q(2*A,L))<beta
        assert 1-3*h>theta*beta and q*Q(78,100)>8*h
        assert Q(7,10)*(1-theta*beta)+4*q+2*e*(1+2*q)<12*q
        assert beta*Q(78,100)>13*q
        assert 2*h+q*(1+Q(1,L))<4*q
        assert 12*q+25*h+48*q<100*q
        count += 1
    print("Exact slack checks", count, "parameter pairs.")

    # Section 8. Boundary N in (10), including the zero-width case Lambda=1.
    n_mesh = 0
    for k,A in product((100,101,127,256,999,10000,10**8),(1,2,3,17,1000,10**6)):
        q = Q(1,k)
        h = q*q/(1000*A)
        L,N = 100*A*k, 10**9*A**3*k**5
        beta,theta = 1-q,1-5*q
        e,gamma = q*q,50*A*h
        assert Q(2*L,N)<=q*h and Q(2*A*L,N)<=h and Q(2*A**2,N)<=h
        assert Q(2*A,N)<=h and Q(A,N)<=Q(1,4)
        assert 17*A*h+h < gamma and (1-q)*(h+q*h) <= h
        assert 3*h+Q(7,10)*q+q*(1+Q(1,L)) <= 4*q
        assert Q(33*7,10) < 30 and 100*q+30*h <= 101*q
        assert 3/h+Q(7,10)/h+2 <= 4/h
        assert A*(2*q/(4*A)+2*h)+gamma<3*q/4
        loss = 4/h * (16*L*A*k) / N
        assert loss==Q(6400000*A**3*k**4,N)<q
        E = Q(7,10)*(1-theta*beta)+4*q+2*e*theta*beta*(1+2*q)+loss
        assert E < 10*q and Q(78,100)*beta-q-E>0
        assert (Q(3,2)/h+1)*Q(7,10)/h<=2/h**2<=q*N
        assert theta*(1+2*q)+q<1
        assert h<beta*e and beta*(e-gamma)>20*A*h+h
        assert Q(7,10)*(12*q+26*h)+4*E<=100*q
        assert 8*10**9*k**8>=10**9*(k+1)**3*k**5
        n_mesh+=1
    print("Finite threshold and error inequalities passed for",n_mesh,"mesh pairs.")

    # Section 9. The auxiliary magnification R may be nonintegral.
    for a,A in [(Q(1,1000),Q(5,2)),(Q(1,5),Q(2)),(Q(1),Q(10**3))]:
        k=10**7
        q=Q(1,k)
        h=q*q/2000
        theta=1-(5+3/a)*q
        assert 0<theta<=1-5*q
        for rho in [a,(a+A)/2,A]:
            assert theta*(rho+2*q)<=rho-q
            assert q*(rho+Q(7,10)/(200*k))+2*h<=(A+3)*q
            # Compare a test size that leaves too little room against a larger size.
            if rho==A:
                assert q*(10**40+1)/rho < 2/h**2
            N=10**48+1
            R=N/rho
            assert theta*(rho+2*q)*R+q*R<=N
            assert 2/h**2<q*R
        beta=1-q
        upper=Q(7,10)*(1-theta*beta)+(A+3)*q+2*q*q*(A+2*q)
        assert Q(78,100)*beta-q-upper>Q(1,2)

    # Toy LP with three fixed pattern types and one variable count bound.
    def award(v):
        rows=[[-1,0,0,0],[0,-1,0,0],[0,0,-1,0],[1,1,1,1],[-1,-1,-1,-1],[1,2,4,v]]
        return min(5*x+2*y+z for x,y,z in vertices(rows,3))
    values=[award(Q(i,8)) for i in range(8,41)]
    assert [values[i] for i in (0,8,24,32)]==[5,2,1,1]
    assert all(x>=y>=z and x+z>=2*y for x,y,z in zip(values,values[1:],values[2:]))
    print("Variable-budget slack and 33 exact toy LP values checked for monotonicity and convexity.")
