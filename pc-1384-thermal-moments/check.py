"""Exact arithmetic throughout. Displayed endpoints are rounded outwards."""
from fractions import Fraction as F
from math import factorial as fac, comb, gcd
from collections import defaultdict
from itertools import product


def show(x, up=False, digits=11):
    m=10**digits
    z=-((-x*m)//1) if up else (x*m)//1
    return ('-' if z<0 else '')+str(abs(z)//m)+'.'+str(abs(z)%m).zfill(digits)


def interval(name,x,e):
    print(name,'[',show(x-e),',',show(x+e,True),']')


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def transpose(a):
    return [list(x) for x in zip(*a)]


def rule(n,q):
    # One-spin tilted measure dx/4. Multiplication by x, columns in ascending powers.
    coeff={1:[0],2:[F(1,3),0],3:[0,F(3,5),0],4:[-F(3,35),0,F(6,7),0]}[n]
    def moment(k):return F(0) if k%2 else F(1,2*(k+1))
    G=[[moment(i+j) for j in range(n)] for i in range(n)]
    X=[[coeff[i] if j==n-1 else F(i==j+1) for j in range(n)] for i in range(n)]
    assert mm(G,X)==mm(transpose(X),G)
    H=[[F(0)]*n for _ in range(n)]
    Y=G
    for k in range(max(2*n+1,2*q+1)):
        if k<2*n: assert Y[0][0]==moment(k)
        if k==2*n: assert Y[0][0]<moment(k)
        if k%2==0 and k<=2*q:
            H=[[a+F(2,2**k*fac(k))*b for a,b in zip(r,s)] for r,s in zip(H,Y)]
        Y=mm(Y,X)
    assert H==transpose(H) and mm(H,X)==mm(transpose(X),H)
    return X,H


def hopping(X,G):
    n=len(X)
    # Ordering: impurity then its bath, repeated for the other spin.
    h=[[F(0)]*(n+1) for _ in range(n+1)]
    for i in range(n):
        h[i+1][1:]=X[i]
        h[i+1][0]=F(3,2)*int(i==0)
        h[0][i+1]=F(3,2)*G[0][i]
    gram=[[F(1)]+[F(0)]*n]+[[F(0)]+row for row in G]
    assert mm(gram,h)==mm(transpose(h),gram)
    D=1
    for row in h:
        for v in row: D=D*v.denominator//gcd(D,v.denominator)
    C=[[int(v*D) for v in row] for row in h]
    assert all(F(C[i][j],D)==v for i,row in enumerate(h) for j,v in enumerate(row))
    return D,C


def size(x):
    return bin(x).count('1')


def hop(s,H):
    for j in range(len(H)):
        if s>>j&1:
            a=s^(1<<j)
            for i,row in enumerate(H):
                if row[j] and not a>>i&1:
                    sign=(-1)**(size(a% (1<<i))+size(a% (1<<j)))
                    yield a|(1<<i),-sign*row[j]


def traces(n,q=4,m=92):
    D,H=hopping(*rule(n,q))
    assert m%2==0
    tr=[0]*4
    groups=defaultdict(list)
    for a,b in product(range(2**(n+1)),repeat=2):
        groups[size(a),size(b)].append((a,b))
    for states in groups.values():
        d=len(states)
        rows=[[] for _ in states]
        pos={s:i for i,s in enumerate(states)}
        for j,(a,b) in enumerate(states):
            rows[j].append((j, -D if (a^b)&1==0 else D))
            for c,v in hop(a,H):rows[pos[c,b]].append((j,v))
            for c,v in hop(b,H):rows[pos[a,c]].append((j,v))
        P=[[int(i==j) for j in range(d)] for i in range(d)]
        den=1
        for k in range(m,0,-1):
            den*=D*k
            R=[]
            for i,row in enumerate(rows):
                t=[0]*d
                t[i]=den
                for j,v in row:
                    t=[x+v*y for x,y in zip(t,P[j])]
                R.append(t)
            P=R
        for j,(a,b) in enumerate(states):tr[(a&1)+2*(b&1)]+=P[j][j]
    assert den==D**m*fac(m)
    assert 0<min(tr) and tr[0]==tr[3] and tr[1]==tr[2]
    # ell=14 bounds the physical operator norm for both sizes.
    assert n in (3,4)
    rel=F(3**28*14**(m+1),fac(m+1))
    b=F(1,2)
    quadr=F(9,4)*4*b**(2*n)/fac(2*n)*F(2,2**(2*n))
    dress=F(9,4)*4*b**(2*q+2)/fac(2*q+2)
    assert rel<1
    err=quadr+dress+rel
    print('n, q, degree, dimension, largest block',n,q,m,2**(2*n+2),max(map(len,groups.values())))
    p=[F(v,sum(tr)) for v in tr]
    print('computed populations',*(show(x) for x in p))
    print('trace distance upper',show(err,True),'relative polynomial error < 1e-18' if rel<F(1,10**18) else show(rel,True))
    interval('continuum double occupancy',p[3],err)
    return p[3],err


def deficient():
    # Three rank-one matrix atoms, first two weights do not commute.
    # Two channels times two powers give four columns on a space of rank three.
    z=[F(-1),F(0),F(1)]
    V=[[1,0],[1,1],[0,1]]
    X=[[-1,0,0],[0,0,0],[0,0,1]]
    # Basis B0, B1, x B0. The fourth column x B1 equals B1-B0-x B0.
    A=[[F(i),F(j),e*i] for (i,j),e in zip(V,z)]
    G=mm(transpose(A),A)
    assert G==[[2,1,-1],[1,2,0],[-1,0,1]]
    Y=[[0,-1,0],[0,1,0],[1,-1,-1]]
    assert mm(X,A)==mm(A,Y) and mm(G,Y)==mm(transpose(Y),G)
    Z=G
    for k in range(8):
        moment=[[sum(e**k*row[i]*row[j] for e,row in zip(z,V)) for j in range(2)] for i in range(2)]
        assert [r[:2] for r in Z[:2]]==moment
        Z=mm(Z,Y)
    print('noncommuting weights: 4 columns compress to 3, matrix moments verified to order 7')


def calc_second():
    # Enclose the bare double occupation and the two single-hop time integrals.
    def integral(sign):
        return sum(F(comb(2*k,i)*(-1)**i*(2*sign)**j,
                     2*2**(2*k-i)*fac(2*k+1)*fac(j)*(i+j+1)*(i+j+2))
                   for k in range(7) for i in range(2*k+1) for j in range(26))
    e2=sum(F(2**j,fac(j)) for j in range(26))
    u=F(1,1)/(2*(1+e2))
    plus,minus=integral(1),integral(-1)
    # |K-K_6| <= 2^-14/14!, |exp-exp_25| <= 9*2^26/26!
    eps=F(9,2**14*fac(14))+F(9*2**26,fac(26))
    assert eps<F(1,10**14)
    assert 0<u<F(1,10) and 0<minus<plus<2
    shift=F(9,2)*u*(1-2*u)*(plus-minus)
    c=F(9,2)*(2*u*plus+(1-2*u)*minus)
    t=u+shift
    r=u+shift/(1+c)
    delta=F(1,10**11)
    interval('bare double occupancy',u,delta)
    interval('second order of normalized state',t,delta)
    interval('ratio after second order of unnormalized weights',r,delta)
    return t,r,delta


if __name__=='__main__':
    deficient()
    for n in range(1,5):rule(n,4)
    print('one spin: exact moments through 2n-1, first missed moment at 2n, n=1..4')
    old,oe=traces(3)
    x,e=traces(4)
    assert e<F(10,10**9) and abs(x-old)<oe+e
    t,r,d=calc_second()
    for y in (t,r):
        print('double occupancy discrepancy at least',show(abs(y-x)-d-e))
    assert t-x-d-e>F(2534,100000) and x-r-d-e>F(1975,100000)
    print('finite checks passed')
