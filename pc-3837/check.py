"""Exact algebra and finite checks for the folded gas. Python 3, assertions on."""
from fractions import Fraction as Q
from itertools import product
assert __debug__


def frac(x):
    return x - int(x // 1)


def contact(n, x, y, U, V):
    z, S = frac(x-y), U+V
    d = int(n*z)
    G = -d*z+Q(d*(d+1), 2*n)
    Y = frac(y+G)
    A = (U+d*S)/n
    return frac(Y+n*z), Y, A, S-A


def reverse(n, X, Y, A, B):
    S = A+B
    d = int(n*A/S)
    z = (frac(X-Y)+d)/n
    y = frac(Y+d*z-Q(d*(d+1), 2*n))
    U = n*A-d*S
    return frac(z+y), y, U, S-U


def algebra(n):
    m = []
    for d in range(n):
        # Angle Jacobian in x,y order, and energy matrix.
        A = ((n-d, 1-n+d), (-d, 1+d))
        M = ((Q(d+1,n), Q(d,n)), (Q(n-1-d,n), Q(n-d,n)))
        for i, j in product(range(2), repeat=2):
            assert sum(A[k][i]*M[k][j] for k in range(2)) == int(i == j)
        assert sum(M[row][0] for row in range(2)) == 1
        assert sum(M[row][1] for row in range(2)) == 1
        m.append(M)
        for y, U, V in product([Q(1,17), Q(13,19)], [Q(1,3), Q(7)], [Q(4,7), Q(11)]):
            x = frac(y+(d+Q(2,5))/n)
            out = contact(n, x, y, U, V)
            assert min(out[2:]) > 0 and sum(out[2:]) == U+V
            assert reverse(n, *out) == (x,y,U,V)
        z = Q(d+1,n)
        assert -d*z+Q(d*(d+1),2*n) == -(d+1)*z+Q((d+1)*(d+2),2*n)
    assert frac(-Q(n-1,2)) == 0
    t = Q(n-1,2*n)
    for i, j in product(range(2), repeat=2):
        assert sum(mat[i][j] for mat in m)/n == (1-t if i==j else t)
    # The failed section retaining y gives a nonzero mixed term.
    def mixed(common_slope,digit):
        return common_slope+n*Q(digit,n)
    for digit in range(n):
        assert mixed(-digit,digit) == 0
        if digit:
            assert mixed(0,digit) != 0
    return t


def rank_balance(n,L,t,hot,cold):
    # Independent transfer in the two travelling means, starting
    # with a unit heat difference at the hot-end incoming/outgoing link.
    A, B = Q(0), Q(-1)
    for k in range(1,L):
        next_B = (B-t*A)/(1-t)
        next_A = (1-t)*A+t*next_B
        assert next_A-next_B == 1
        A, B = next_A, next_B
    # hot = T_h - B_0 and cold = A_last - T_c, with j=1.
    D = -1+hot - (A-cold)
    c = Q(n-1,n+1)
    assert D == (L-1)*c + hot + cold - 1
    assert D/(2*(c*(L-1)+7)) <= Q(1,2) <= D/(2*(c*(L-1)+1))
    if n==3:
        assert D/(L+13) <= Q(1,2) <= D/(L+1)


def endpoints(g,f):
    return max(a, g+f-b), min(b, g+f-a)


def update(g,f,d):
    t = (g+endpoints(g,f)[d])/2
    return t, g+f-t


a, b = Q(7,4), Q(9,4)
grid = [a+Q(k,24) for k in range(1,12)]
total=0
for g,f,G,F in product(grid,repeat=4):
    s = g+f-G-F
    eta = [Q(1,2) if s==0 else (hi-lo)/s
           for hi,lo in zip(endpoints(g,f),endpoints(G,F))]
    assert min(eta)>=0 and max(eta)<=1 and sum(eta)==1
    assert max(eta)/2 >= Q(1,4) and max(1-z for z in eta)/2 >= Q(1,4)
    for d in (0,1):
        w,v=update(g,f,d)
        assert a<w<b and a<v<b and w+v==g+f
        assert w-update(G,F,d)[0] == (g-G+eta[d]*s)/2
    total+=1
print('Gap secants and both update directions:',total)
count=0
for n in [3,5,7,9,11,13,15]:
    t=algebra(n)
    for L,h,c in product([6,7,10,17,43,101], [1,2,4], [1,3,4]):
        rank_balance(n,L,t,h,c)
        count+=1
    print('n',n,'mean transfer',t,'limiting conductivity',Q(n+1,2*(n-1)))
print('Rank balance and endpoint bounds:',count)
# Normalize current by the physical interval, even on the limiting example.
assert Q(6+1,2)*Q(2,7) == 1
assert Q(2,7) > Q(1,6+1)  # erroneous use of heat per turn for a unit input difference
for i in range(101):
    tail=Q(i,100)
    assert 0 <= Q(1,2)*(1+tail/(1+tail)) <= Q(3,4)
print('Exact checks passed.')
