"""Exact auxiliary checks for the total-scattering bound. Standard library only."""
from fractions import Fraction as F
from math import factorial as fact

def atan_bounds(x, n=8):
    assert 0 < x < 1 and n % 2 == 0
    lo=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    return lo,lo+x**(2*n+1)/(2*n+1)

def exp_upper(x,n=20):
    assert x < n+2
    return sum(F(x**j,fact(j)) for j in range(n+1))+F(x**(n+1),fact(n+1))/(1-F(x,n+2))

# Machin's identity with alternating rational bounds.
l1,r1=atan_bounds(F(1,5))
l2,r2=atan_bounds(F(1,239))
pl=F(314,100)
pu=F(22,7)
assert pl<16*l1-4*r2<16*r1-4*l2<pu
assert exp_upper(4)<55 and exp_upper(1)<F(11,4)
assert atan_bounds(F(1,3),2)[0]/pu>F(1,10)

def series_bounds(xi,filled,phase,ml):
    # a=2, b=4, R=1, electric susceptibility 3. filled is the volume fraction.
    A=xi*4*pl*filled/(1+3*phase)**2
    H=2*xi*4*pu*filled
    N=32
    def valid(t):
        return 2048*H*(t+1)*8**(t-1)<=ml**2*A*fact(t-1)
    while not valid(N):N+=1
    assert N>=32 and (N==32 or not valid(N-1))
    n=N-1
    assert F(16,N)<=F(1,2)
    # Union bound and Taylor tail including every order >= n.
    t0=128*H/ml
    assert 2*64*H/t0==ml
    tail=(N+1)*t0*8**n/fact(n)/(1-F(16,N))
    assert tail<=ml*A/8
    sigma=4*ml**2*A**2/(256*pu*(N+1)**2)
    print('xi',xi,'volume fraction',filled,'N',N,'floor exceeds',str((sigma*10**19).__floor__())+'e-19')
    return N,sigma

def example():
    N,s=series_bounds(F(2),F(1),55,F(1,10))
    assert N==41 and s>F(234,10**16)
    K,t=series_bounds(F(2),F(1,2),55,F(1,10))
    assert K==N and t==s/4
    m=atan_bounds(F(4,33),2)[0]/pu
    L,u=series_bounds(F(1,2),F(1,2),F(11,4),m)
    assert u>t
    # Mie a_1 at k=pi, unit radius. Bound its squared numerator from
    # below and the magnitude of the imaginary denominator from above.
    re=3/(2*pu)
    im=2-3/(2*pu**2)
    assert 2-3/(2*pl**2)>0 and 6/pu*re**2/(re**2+im**2)>F(11,100)
    print('Mie electric dipole contribution exceeds 0.11 for the full sphere')
    return {2,3,8,16,N,L}

def legendre(n):
    # Axis variable t=theta.d. Use measure dt/2 and polynomial 4*pi*D_N.
    def shift(a):return [F(0)]+a
    def add(a,b):
        c=[F(0)]*max(len(a),len(b))
        for row in (a,b):
            for j,v in enumerate(row):c[j]+=v
        return c
    def times(x,a):return [x*b for b in a]
    def moment(a,m):
        return sum(c/(j+m+1) for j,c in enumerate(a) if (j+m)%2==0)
    P=[[F(1)],[F(0),F(1)]]
    for l in range(1,n):
        P.append(times(F(1,l+1),add(times(2*l+1,shift(P[l])),times(-l,P[l-1]))))
    D=[]
    for j,p in enumerate(P):
        assert sum(p)==1
        D=add(D,times(2*j+1,p))
    assert all(moment(D,k)==1 for k in range(n+1))
    assert moment(D,n+1)!=1
    assert sum(t*moment(D,j) for j,t in enumerate(D))==(n+1)**2
    print('N',n,'reproduces all axis powers through N and fails at N+1 as expected')

def phase_test():
    # Polynomial numerator identity for W(q), using W(q)^3=|q|^2 W(q).
    from itertools import product
    def cross(x,y):
        return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]
    def W(q,f):
        return [-j for j in cross(q,f[3:])]+cross(q,f[:3])
    cnt=0
    for q in product(range(-2,3),repeat=3):
        for j in range(6):
            f=[int(i==j) for i in range(6)]
            l=sum(x*x for x in q)
            w=W(q,f)
            assert W(q,W(q,w))==[l*t for t in w]
            v=[q[i%3]*q[j%3] if i//3==j//3 else 0 for i in range(6)]
            assert W(q,w)==[l*x-y for x,y in zip(f,v)]
            cnt+=1
    assert W([0,0,1],[1,0,0,0,1,0])==[1,0,0,0,1,0]
    print('Free Maxwell symbol identities verified on',cnt,'basis tests')

if __name__=='__main__':
    assert __debug__
    for degree in sorted(example()):legendre(degree)
    phase_test()
