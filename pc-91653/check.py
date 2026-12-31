"""Exact finite tests only. Standard library, Python 3.9+."""
from fractions import Fraction as F
from itertools import product
from math import prod
from collections import Counter

# Real 2x2 matrices are stored as four integers with common scale suppressed.
def matmul(A, B):
    a,b,c,d = A
    e,f,g,h = B
    return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h

def effect(A):
    a,b,c,d = A
    return a*a+b*b+c*c+d*d, a*a+c*c-b*b-d*d, 2*(a*b+c*d)

def weights(A, basis):
    # Twice the Born weights, calculated by applying the branch to the kets.
    a,b,c,d = A
    if basis:
        return (a+b)**2+(c+d)**2,(a-b)**2+(c-d)**2
    return 2*(a*a+c*c),2*(b*b+d*d)

def branch(A,j,h,seed):
    # Filter following a rotation chosen from broadcasts through the past layer.
    a,b = [(1,0),(4,3),(8,15),(3,4)][(j+3*h+seed)%4]
    u,v = [(4,3),(24,7),(12,5),(1,0),(1,1)][(2*j+h+seed)%5]
    M,N = [matmul((a*r,b*r,-b*s,a*s),A) for r,s in [(u,v),(v,u)]]
    den = (a*a+b*b)*(u*u+v*v)
    L,R = effect(M),effect(N)
    assert all(x+y==den*z for x,y,z in zip(L,R,effect(A)))
    return [(B,F(T[0],den*effect(A)[0])) for B,T in [(M,L),(N,R)] if T[0]]

def crossed(e,j,t):
    n,z,x = e
    return j+1>t and 2*(x*x+z*z)>=n*n

def check(m,seed):
    bits = list(product(range(2),repeat=m))
    counts = Counter()
    def visit(As,h,t,stop):
        E = list(map(effect,As))
        assert all(z*z+x*x<=n*n and n>0 for n,z,x in E)
        # Reconstruct the posterior using two representations of each local effect.
        B = [[weights(A,a) for a in range(2)] for A in As]
        for j,(n,z,x) in enumerate(E):
            assert B[j]==[(n+z,n-z),(n+x,n-x)]
        p = {w:prod(B[j][w[j-1] if j else 0][w[j]] for j in range(m))
             for w in bits}
        S = sum(p.values())
        assert S==prod(2*e[0] for e in E)
        if t==m-1:
            counts['records']+=1
            if stop is None:
                counts['none']+=1
                assert not crossed(E[-1],m-1,t)
                stop=m-1
            error = min(sum(p[w] for w in bits if sum(w[1:])%2==b) for b in range(2))
            for i in range(1,m):
                n,z,x = E[i]
                D = sum(p[w]*(n-abs((z,x)[w[i-1]])) for w in bits)
                # 2 error*n >= (1-1/sqrt(2))*D.
                assert D>=0 and 2*max(0,D-2*error*n)**2<=D**2
                counts['parity tests']+=1
            g = E[stop]
            D = sum(p[w]*(g[0]-abs(g[1+w[stop-1]])) for w in bits)
            return F(1),F(D,S*g[0]),F(2*error,S)
        kids = [branch(A,j,h,seed) for j,A in enumerate(As)]
        mass = deficit = loss = F(0)
        for idx,combo in enumerate(product(*kids)):
            Ms,probs = zip(*combo)
            prob = prod(probs)
            L = list(map(effect,Ms))
            new = [j for j,e in enumerate(L) if crossed(e,j,t+1)]
            I = stop
            if I is None and new:
                I = max(new)
                counts['crossings']+=1
                counts['ties']+=int(len(new)>1)
                counts['later refinement']+=int(t+1<m-1)
                # Changing outputs at every site left of I cannot affect selection.
                assert not crossed(E[I-1],I-1,t)
                for prefix in product(*kids[:I]):
                    alt = [effect(a) for a,b in prefix]+L[I:]
                    assert max(j for j,e in enumerate(alt) if crossed(e,j,t+1))==I
            w,d,r = visit(Ms,19*h+idx+1,t+1,I)
            mass += prob*w
            deficit += prob*d
            loss += prob*r
        assert mass==1
        return mass,deficit,loss
    _,D,L = visit([(1,0,0,1)]*m,0,0,None)
    # D>=3/4-1/sqrt(2) and L>= (1-1/sqrt(2))*D.
    assert D>=0 and 2*max(0,F(3,4)-D)**2<=1
    assert 2*max(0,D-L)**2<=D**2
    return counts

if __name__=='__main__':
    counts=Counter()
    for m in (2,3,4):
        for seed in range(5):
            counts.update(check(m,seed))
    assert all(counts[k]>0 for k in ('none','ties','later refinement'))
    for key in sorted(counts):
        print(key,counts[key])
    print("Exact adaptive-filter checks passed for 15 finite protocols.")
