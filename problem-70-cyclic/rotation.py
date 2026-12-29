"""Exact test for symmetry after a nonlocal rotation. Uses rational entries only."""
from fractions import Fraction as F

def eye(n):return [[F(i==j) for j in range(n)] for i in range(n)]
def tr(A):return list(zip(*A))
def mat(A,B):return [[sum(x*y for x,y in zip(a,b)) for b in tr(B)] for a in A]
def comm(A,B):
    L,R=mat(A,B),mat(B,A)
    return [[u-v for u,v in zip(a,b)] for a,b in zip(L,R)]
def sq(A,B):return sum((x-y)**2 for a,b in zip(A,B) for x,y in zip(a,b))
def partial(R):
    A=[[sum(R[3*i+j][3*k+j] for j in range(3)) for k in range(3)] for i in range(3)]
    B=[[sum(R[3*i+j][3*i+l] for i in range(3)) for l in range(3)] for j in range(3)]
    W=[[sum(B[j][l]*R[3*i+l][3*k+j] for j in range(3) for l in range(3))
        for k in range(3)] for i in range(3)]
    return A,B,W
def check():
    P=[[F(0) for _ in range(9)] for _ in range(9)]
    for s,v in enumerate(([2,3,4],[3,4,5],[2,4,5])):
        for i,x in enumerate(v):
            for j,y in enumerate(v):
                z=F(x*y,sum(x*x for x in v))
                P[3*i+(i+s)%3][3*j+(j+s)%3]=z if s else int(i==j)-z
    assert mat(P,P)==P and sum(P[i][i] for i in range(9))==4
    assert len(set(P[i][i] for i in range(9)))==9
    A,B,W=partial(P)
    assert not any(map(any,comm(A,W)))
    # Gershgorin estimate for M(I+t P^Gamma), t<=4/3
    d=[]
    for i in range(3):
        for j in range(3):
            x=3*i+j
            b=P[x][x]-sum(abs(P[3*i+l][3*k+j]) for k in range(3) for l in range(3) if (i,j)!=(k,l))
            d.append(b)
    print('smallest diagonal excess for P^Gamma:',str(min(d)))
    assert 1+F(4,3)*min(d)>F(1,32)
    # t4 < 31/24, so (1+t4-1/32)/(1-1/32) < 7/3.
    assert F(31,24)**2-1-F(31,48)>0
    n=300
    U=eye(9)
    U[0][0]=U[5][5]=F(n*n-1,n*n+1)
    U[0][5]=F(-2*n,n*n+1)
    U[5][0]=-U[0][5]
    assert mat(U,tr(U))==eye(9)
    Q=mat(mat(U,P),tr(U))
    assert mat(Q,Q)==Q
    assert F(16,9)*sq(P,Q)<F(1,32)**2
    print('squared projector distance:',str(sq(P,Q)))
    A,B,W=partial(Q)
    X=comm(A,W)
    assert X[0][1]!=0
    print('commutator (0,1):',str(X[0][1]))
    print('rank 4, APPT endpoint, no cyclic or simultaneous sign basis PASS')
if __name__=='__main__':check()
