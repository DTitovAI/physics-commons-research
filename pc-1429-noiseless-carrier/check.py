"""Exact tests of carrier extraction, channel orientation and moving frames."""
from fractions import Fraction as F
assert __debug__
def T(A):
    return list(map(list,zip(*A)))
def mul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def prod(A,*tail):
    for B in tail:
        A=mul(A,B)
    return A
def invsp(A):
    return prod(T(J),T(A),J)
def zero(A):
    return not any(any(row) for row in A)

I=[[int(i==j) for j in range(4)] for i in range(4)]
J=[[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]]
N=T(I[:2])
G=T(I[2:])
# Equal mixture of q-displaced coherent states (+/-1) on mode one, vacuum
# on mode two. The extra factor cos(z_1) makes H=span(p1,q2,p2).
H=T(I[1:])
L=[[F(t,2) for t in r] for r in J]
# One direction of H leaves it. The two columns of G stay. Check also
# after a nonorthogonal symplectic change z -> U z in the old labels.
U=[[1,0,2,0],[0,1,0,0],[0,0,1,0],[0,-2,0,1]]
V=invsp(U)
assert mul(U,V)==I and prod(T(U),J,U)==J
for W in (I,U):
    n,d,u=(mul(invsp(W),B) for B in (N,G,H))
    C=[[F(t,2) for t in r] for r in mul(T(W),W)]
    Lw=mul(J,C)
    assert mul(T(Lw),J)==C
    test=W[:1]
    assert zero(mul(test,u))
    assert prod(test,Lw,u)==[[F(1,2),0,0]]
    assert prod(Lw,d)==prod(d,[r[2:] for r in L[2:]])
    assert zero(prod(T(d),J,n)) and prod(T(n),J,n)==[r[:2] for r in J[:2]]
print('least carrier of coherent mixture, with and without a symplectic shear: two dimensions')
# A QND noise column leaves a line in the first mode, no pair.
assert prod(T(N),T(I[:1]),I[:1],N)==[[1,0],[0,0]]
# A moving physical drift M=O diag(1,1,r,r), rotation plus damping.
# The instantaneous noise columns are O G. Check pullback for the
# canonical two-plane at rational snapshots of the moving frame.
for u in [F(0),F(1,2),F(1),F(3,2)]:
    c,s=(1-u*u)/(1+u*u),2*u/(1+u*u)
    O=[[c,0,-s,0],[0,c,0,-s],[s,0,c,0],[0,s,0,c]]
    r=1/(1+u)
    M=[[a*(1 if j<2 else r) for j,a in enumerate(row)] for row in O]
    Mi=[[F(a)/(1 if i<2 else r) for a in row] for i,row in enumerate(T(O))]
    assert prod(T(O),J,O)==J and mul(Mi,M)==I
    B=mul(O,G)
    w=mul(T(Mi),N)
    assert zero(mul(T(B),w)) and mul(T(M),w)==N
    assert prod(T(w),J,w)==[row[:2] for row in J[:2]]
    if u==F(1,2):
        assert not zero(prod(T(B),Mi,N))
        assert not zero(prod(T(B),N))
print('rank-one diffusion fails the pair test, moving frame passes all four snapshots')
# Stable mixing drift A with two quadratures mixed between modes, and
# a stationary second port: instantaneous test passes, next derivative fails.
A=[[0,0,-1,0],[0,0,0,-1],[1,0,-1,0],[0,1,0,-1]]
assert zero(mul(T(G),N)) and prod(T(G),T(A),N)==[[-1,0],[0,-1]]
print('fixed initially dark plane exposed at first derivative')
