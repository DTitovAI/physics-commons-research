"""Rational verification of the two shifted seven-particle examples. Standard library."""
from fractions import Fraction as Q
from itertools import combinations

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def sub(a,b):
    return [x-y for x,y in zip(a,b)]

def inv(M):
    n=len(M)
    A=[row+[Q(k==j) for k in range(n)] for j,row in enumerate(M)]
    for j in range(n):
        i=next(i for i in range(j,n) if A[i][j])
        A[i],A[j]=A[j],A[i]
        A[j]=[t/A[j][j] for t in A[j]]
        for i in range(n):
            if i!=j:
                c=A[i][j]
                A[i]=[x-c*y for x,y in zip(A[i],A[j])]
    assert all(A[i][j]==int(i==j) for i in range(n) for j in range(n))
    return [row[n:] for row in A]

def balance_row(i,j,v,n):
    # lift r_ij = x_i-x_j+A_ij, site zero pinned
    return [Q(int(l==i)-int(l==j))*d for l in range(1,n) for d in v]

def unit(x,y):
    b=1+x*x+y*y
    return [2*x/b,2*y/b,(2-b)/b]

def example():
    t=Q(1,10000000)
    a=2*t/(1+t*t)
    b=(1-t*t)/(1+t*t)
    outer=[(6,0,[b,Q(0),-a]),(6,1,[-3*b/5,4*b/5,-a]),
           (6,2,[-3*b/5,-4*b/5,-a]),(6,3,[Q(0),Q(0),Q(1)])]
    loads=[Q(6),Q(5),Q(5),16*a]
    assert all(dot(c,loads)==0 for c in zip(*(e[2] for e in outer)))
    points=[(10,-7),(-10,-2),(-3,-3),(-6,-7),(7,-8),
            (8,3),(-9,-10),(-8,-4),(-3,6),(9,-10),
            (7,-4),(10,7),(3,-3),(4,8),(-2,-10)]
    inner=[(i,j,unit(Q(x,8),Q(y,8))) for (i,j),(x,y) in zip(combinations(range(6),2),points)]
    B=[balance_row(*edge,6) for edge in inner]
    C=[balance_row(*edge,6) for edge in outer]
    forces=[-dot(row,[dot(col,loads) for col in zip(*C)])
            for row in inv([list(row) for row in zip(*B)])]
    assert min(map(abs,forces))>0
    edges=[(i,j,[x if z>0 else -x for x in v]) for (i,j,v),z in zip(inner,forces)]+outer
    assert all(dot(v,v)==1 for _,_,v in edges)
    A=[balance_row(*edge,7)+[Q(-1)] for edge in edges]
    D=inv(A)
    f=list(map(abs,forces))+loads
    f=[x/sum(f) for x in f]
    assert min(f)>0 and f==[-x for x in D[-1]]
    # infinity norm of the inverse in pinned Cartesian coordinates, including size
    K=max(sum(map(abs,row)) for row in D)
    S=sum(f[-4:-1])
    assert K<34 and S>Q(1,4)
    # Let y=(u,delta)/q. On ||y||_inf<=K the pair differences have norm <=4K.
    L=8*a*K+16*a*a*K*K
    assert L<Q(1,2)
    assert 8*a*K*(S+f[-1])+8*a*a*K*K<S/4
    assert 2*a+4*a*a*K<Q(1,2) and 4*a*a*K<a/4
    assert 2*K*a*a<1
    assert f[-1]<min(f[:-1])
    # Active lifts have length 1, inactive p4 lifts are +/- (1+a)e_z,
    # p5 has length 2 along x. They fit in the box of side 8.
    # At the middle of the returning branch in the minus example the margin
    # may be zero. Use t=3a/2 for a strict overlap.
    loss=a/2-4*a*a*K
    assert loss>0 and (1-loss)**2<1-2*K*a*a
    # Before the endpoint no other lift can be encountered in the plus case.
    assert 1+a-4*a*a*K>1 and 2-2*a-4*a*a*K>1
    assert 8-(2+2*a+4*a*a*K)>1
    print("7 sites, 19 independent constraints, 2 inactive pairs, all loads positive")
    print("height",a,"K <=",int(K)+1,"1/S <=",int(1/S)+1)
    print("contraction <",Q(1,2),", diameter sign and clearance tests passed")
    print("same gap and force lists: plus reaches return, minus blocked before 3a/2")
    assert Q(9,10)*2*(1-Q(413,1000))>1
    print("window check 2 * 0.90 * (1 - 0.413) =",2*Q(9,10)*(1-Q(413,1000)))
if __name__=="__main__":
    example()
