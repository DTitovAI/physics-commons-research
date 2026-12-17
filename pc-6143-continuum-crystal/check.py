"""Rational-grid geometry and finite Dirichlet-bridge diagnostics. Python 3.9+."""
from itertools import combinations
from math import exp, floor

def circle():
    # Unit = twenty ticks, core = fifteen, allowed spread = four.
    marks = [set(c) for k in range(1, 7) for c in combinations(range(20), k)
             if all(min(j-i, 20+i-j) <= 4 for i,j in combinations(c, 2))]
    assert all(any(all((x-s)%20 <= 4 for x in c) for s in c) for c in marks)
    # Every clique is contained in five successive residues, and larger
    # cliques are excluded because even a six-mark subset cannot occur.
    assert max(map(len, marks)) == 5
    print("compatible mark sets on 20 ticks", len(marks))
    for n in (3, 4, 5, 6):
        size = n*20
        count = zeros = 0
        def extend(p):
            nonlocal count, zeros
            if len(p) == n:
                gaps = [j-i for i,j in zip(p,p[1:]+[size])]
                assert min(gaps) >= 16 and max(gaps) <= 24
                count += 1
                zeros += int(all(x == 20 for x in gaps))
                return
            for x in range(p[-1]+15,size-15*(n-len(p))+1):
                if all(min((x-i)%20,(i-x)%20) <= 4 for i in p):
                    extend(p+[x])
        extend([0])
        assert count == 5**n-4**n and zeros == 1
        print("ring",n,"anchored zero-tail configurations",count,"classical zeros",zeros)

def midpoint(n, edge, left, right, k, j):
    # Integrate a time-discretized Gaussian chain on a grid. Times -1,0,1.
    # n is the number of time steps to zero from either endpoint.
    dt = 1/n
    xs = [r/80 for r in range(-79,80)]
    def walk(x, side):
        a, v = [x], [1.]
        for step in range(1,n+1):
            t = side*(1-step*dt)
            b = [sum(p*exp(-(u-z)**2/(4*k*dt)) for z,p in zip(a,v))*
                 exp(-dt*j*((u-left(t))**2+(u-right(t))**2)*(0.5 if step==n else 1))
                 for u in xs]
            a,v=xs,[y/sum(b) for y in b]
        return v
    p,q = walk(edge[0],-1),walk(edge[1],1)
    w = [u*v for u,v in zip(p,q)]
    return sum(x*y for x,y in zip(xs,w))/sum(w)

if __name__ == "__main__":
    circle()
    for k in (0.07,0.25,1.):
        base = midpoint(5,(-.3,.1),lambda t:.2*t,lambda t:-.3*t,k,1.)
        up = midpoint(5,(.2,.6),lambda t:.2*t+.5,lambda t:-.3*t+.5,k,1.)
        assert 0 < up-base < .5
        print("finite bridge, kappa",k,"wall response %.8f, free 0.5"%(up-base))
