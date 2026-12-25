"""Exact finite checks for the continuation and the corner computation."""
from fractions import Fraction as Q
from itertools import product
from math import cos, sin, pi, log, fsum, prod


def solve(rows, rhs):
    # Gauss-Jordan with several right hand sides, exact on all finite chains.
    n = len(rows)
    a = [row[:] + b[:] for row,b in zip(rows,rhs)]
    for j in range(n):
        i = next(i for i in range(j,n) if a[i][j])
        a[i],a[j] = a[j],a[i]
        a[j] = [t/a[j][j] for t in a[j]]
        for k in range(n):
            if j == k or not a[k][j]:
                continue
            a[k] = [u-a[k][j]*v for u,v in zip(a[k],a[j])]
    return [row[n:] for row in a]


def walk(sites):
    dirs = ((1,0),(-1,0),(0,1),(0,-1))
    return [[sites.index(t) if t in sites else -1
             for dx,dy in dirs for t in [(x+dx,y+dy)]] for x,y in sites]


def kernel(adj):
    n = len(adj)
    eye = [[Q(i == j) for j in range(n)] for i in range(n)]
    return solve([[eye[i][j]-Q(row.count(j),4)
                   for j in range(n)] for i,row in enumerate(adj)],eye)


def exact(sites, p, x, top, reverse):
    adj = walk(sites)
    n = len(sites)
    g = kernel(adj)
    h = [r[x]/g[x][x] for r in g]
    assert h[x] == 1
    th = [Q(0),Q(1,3),Q(2,3),Q(1)]
    # Kill the experiment on any visit to x. Positive counts are active.
    # The value -1 is one sleeper. -1 in the adjacency list denotes the sink.
    starts = []
    for k in range(1,top+1):
        starts.append([tuple(a.count(i) for i in range(n))
                       for a in product(range(n),repeat=k) if x not in a])
    states = list(dict.fromkeys(s for a in starts for s in a))
    edges = {}
    for s in states:
        act = [i for i,v in enumerate(s) if v>0]
        if not act:
            continue
        i = act[-1 if reverse else 0]
        edges[s] = []
        q = p if s[i]==1 else Q(0)
        if q:
            u = list(s)
            u[i] = -1
            edges[s].append((tuple(u),q))
        for j in adj[i]:
            if j==x:
                continue
            u = list(s)
            u[i] -= 1
            if j!=-1:
                u[j] = abs(u[j])+1
            edges[s].append((tuple(u),(1-q)/4))
        for z,w in edges[s]:
            if z not in states:
                states.append(z)
    ix = {z:i for i,z in enumerate(states)}
    mat, rhs = [], []
    for s in states:
        row = [Q(s==z) for z in states]
        for t,w in edges.get(s,[]):
            row[ix[t]] -= w
        mat.append(row)
        rhs.append([Q(0) if s in edges else
                    prod((1-a*h[j] for j,v in enumerate(s) if v==-1),start=Q(1))
                    for a in th])
    sol = solve(mat,rhs)
    out = []
    for k,group in enumerate(starts,1):
        lhs = [sum(sol[ix[z]][j] for z in group)/n**k for j in range(len(th))]
        b = [(1-a*sum(h)/n)**k for a in th]
        assert lhs[-1] == b[-1] and all(a <= c for a,c in zip(lhs,b))
        assert b[-1] <= lhs[0] < 1
        out += lhs
    return out


def corner(n):
    # At (1,1), sine expansion of G1 and diagonal. Even modes have zero sum.
    a = [(i*pi/(n+1), i%2) for i in range(1,n+1)]
    f = 4.0/(n+1)**2
    g = f*fsum((sin(u)*sin(v))**2/(1-(cos(u)+cos(v))/2)
               for u,i in a for v,j in a)
    h = f*fsum((1+cos(u))*(1+cos(v))/(1-(cos(u)+cos(v))/2)
               for u,i in a if i for v,j in a if j)
    return g,h


def main():
    count = 0
    for sites in [[(0,0),(1,0),(0,1)],list(product(range(2),repeat=2)),
                  [(1,0),(0,1),(0,0),(-1,0),(0,-1)]]:
        for x in range(len(sites)):
            for p in [Q(1,5),Q(1,2),Q(5,6)]:
                h1 = exact(sites,p,x,3,False)
                assert h1==exact(sites,p,x,3,True)
                count+=len(h1)
    print('Exact target, input size, sleep probability and marking tests per order:',count)
    for n in range(2,6):
        g = kernel(walk(list(product(range(n),repeat=2))))
        a,b = corner(n)
        assert abs(a-float(g[0][0]))<1e-10 and abs(b-float(sum(g[0])))<1e-10
    goal = 8-64/(3*pi)
    last = None
    for n in [16,32,64,128,256,512]:
        g,h = corner(n)
        print('side %3d  Gcc %.9f  mean-exit %.8f  A/log(side) %.6f'%(n,g,h,h/g/log(n)))
        if last:
            assert last[0] < g < goal+1e-10
        if n==512:
            slope = (h/g-last[1]/last[0])/log(2)
            assert abs(slope-3/(3*pi-8))<0.01
            print('last dyadic slope %.6f   predicted %.6f'%(slope,3/(3*pi-8)))
        last=g,h
    print('OK. Finite diagnostics only.')


if __name__=='__main__':
    main()
