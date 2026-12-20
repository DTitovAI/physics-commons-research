"""Exact LP regression and separate numerical checks. Python 3.9+, standard library."""
from fractions import Fraction as Q
from itertools import product
from math import log2, log, cos, pi, sqrt
from cmath import exp
from random import Random

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def solve(A,b):
    rows=[list(v)+[x] for v,x in zip(A,b)]
    for k in range(len(b)):
        j=next(j for j in range(k,len(b)) if rows[j][k])
        rows[k],rows[j]=rows[j],rows[k]
        piv=rows[k][k]
        rows[k]=[x/piv for x in rows[k]]
        for j in range(len(b)):
            if j!=k:
                rows[j]=[x-rows[j][k]*y for x,y in zip(rows[j],rows[k])]
    return tuple(row[-1] for row in rows)

def ceil_log(x,steps):
    # Smallest k with 2^k >= x^steps for rational x >= 1.
    n,d=x.numerator**steps,x.denominator**steps
    k=(n.bit_length()-d.bit_length())
    if d<<k < n:
        k+=1
    assert (d<<k)>=n and (not k or (d<<(k-1))<n)
    return Q(k,steps)

def triple():
    # d=4, I,Z,Z^2. For M=4 the Weyl spectrum uses Gaussian integers.
    # Common phase and repeated zero phases can be dropped.
    M=4
    phases=[1,1j,-1,-1j]
    entries=[0]+[i*i*z for i in range(1,M+1) for z in phases]
    prices={}
    for b in product(entries,repeat=3):
        if not any(b) or next(x for x in b if x).real<=0:
            continue
        sq=tuple(int(x.real*x.real+x.imag*x.imag) for x in b)
        norm=sum(sq)
        q=tuple(Q(v,norm) for v in sq)
        spectrum=[]
        for h in range(4):
            z=sum(b[j]*phases[h*j%4] for j in range(3))
            spectrum.append(Q(int(z.real*z.real+z.imag*z.imag),4*norm))
        assert sum(spectrum)==1
        a=sum(x*ceil_log(1/x,M*M) for x in spectrum if x)
        if q not in prices or a<prices[q][0]:
            prices[q]=(a,b)
    # Retaining the cheapest identical column is exact.
    cols=sorted(prices)
    costs=[prices[q][0] for q in cols]
    p=(Q(7,10),Q(1,5),Q(1,10))
    basis=[cols.index(tuple(Q(i==j) for j in range(3))) for i in range(3)]
    visited=set()
    while True:
        assert tuple(basis) not in visited
        visited.add(tuple(basis))
        B=[cols[i] for i in basis]
        y=solve(B,[costs[i] for i in basis])
        lam=solve(list(zip(*B)),p)
        assert min(lam)>=0
        entering=next((i for i,q in enumerate(cols) if dot(y,q)>costs[i]),None)
        if entering is None:
            break
        v=solve(list(zip(*B)),cols[entering])
        _,_,j=min((lam[j]/v[j],basis[j],j) for j in range(3) if v[j]>0)
        basis[j]=entering
    assert all(dot(lam,v)==a for v,a in zip(zip(*B),p))
    assert all(dot(q,y)<=cost for q,cost in zip(cols,costs))
    assert dot(p,y)==dot(lam,[costs[i] for i in basis])
    print('Finite LP d=4 M=4, distinct columns',len(cols),'exact value',dot(p,y))
    print('Dual prices',*(str(z) for z in y))
    for i,x in zip(basis,lam):
        print('Weight',x,'seed scaled by 16',prices[cols[i]][1])
    print('Coarse regression only. The uniform lower bound at this mesh is vacuous.')

def rnd_test():
    rng=Random(24)
    max_bias=0.
    for M in (2,3,8,32,128):
        for _ in range(250):
            n=rng.randint(1,6)
            c=[rng.random() if i<n else 0. for i in range(6)]
            c=[v/sqrt(dot(c,c)) for v in c]
            S=0.
            for i,x in enumerate(c):
                j=min(M-1,int(sqrt(x)*M))
                a,b=(j/M)**2,((j+1)/M)**2
                w=(x*x-a*a)/(b*b-a*a)
                z=rng.random()
                h=2*pi/M
                avg=((1-w)*a+w*b)*((1-z)+z*exp(1j*h))
                bias=abs(avg-x*exp(1j*h*z))*M*M
                max_bias=max(max_bias,bias)
                assert bias<=14+1e-10
                assert abs((1-w)*a*a+w*b*b-x*x)<1e-12
                S+=(1-w)*a*a+w*b*b
            assert abs(S-1)<1e-12
    print('Rounding trials 1250, largest scaled coordinate bias %.6f'%max_bias)

def entropy(p):
    return -sum(x*log2(x) for x in p if x>0)

def H(r,x,phase=0):
    t=sqrt(max(0.,1-x*x))
    return entropy([(1-t*cos(phase+2*pi*j/r))/r for j in range(r)])

def edges():
    lo,hi=.5,.99
    for _ in range(48):
        x=(lo+hi)/2
        t=sqrt(1-x*x)
        slope=x*log((1+t/2)/(1-t))/(3*t*log(2))
        if log2(3)-H(3,x)>(1-x)*slope:
            lo=x
        else:
            hi=x
    x0=(lo+hi)/2
    assert abs((1-x0)/2-.088205)<1e-6
    assert abs(H(3,.4)-1.155553)<1e-6
    print('Order three tangent population %.9f, 70/30 cost %.9f'%((1-x0)/2,H(3,.4)))
    for r in range(2,25):
        vals=[]
        for k in range(401):
            x=k/400
            h=H(r,x)
            if not k%10:
                assert all(H(r,x,2*pi*j/(73*r))>=h-2e-12 for j in range(73))
            if r==3 and x>x0:
                h=log2(3)-(1-x)*(log2(3)-H(3,x0))/(1-x0)
                assert h<=H(3,x)+1e-12
            vals.append(h)
        assert min(a+c-2*b for a,b,c in zip(vals,vals[1:],vals[2:]))>=-1e-12
    assert H(3,.95)>log2(3)-.05*(log2(3)-H(3,x0))/(1-x0)+1e-6
    print('Phase and convexity samples passed, orders 2 through 24')
    F=17/18
    gamma=(sqrt(F)+sqrt(2*(1-F)))**2/3
    constrained=entropy([gamma,(1-gamma)/2,(1-gamma)/2])
    roof=log2(3)+3*(F-1)
    assert constrained>roof and 1.418877<constrained<1.418878
    print('Qutrit isotropic calibration %.9f > %.9f'%(constrained,roof))

def check_evaluator():
    from evaluate import evaluate, cost_error, above, price, root
    for d in (3,4,5,6,13,47):
        for M in (2,3,8,16,21,32,64,128,1024):
            x=min(1-1/d,28*d/(M*M))
            bound=entropy([x,1-x])+x*log2(d-1)+1/(M*M)
            assert abs(float(cost_error(d,M))-bound)<1e-9
    assert cost_error(3,2)>Q(18,10)
    for n in range(2,45):
        for j in range(n):
            a,b=root(Q(j,n),24)
            assert abs(complex(a,b)/2**24-exp(2j*pi*j/n))<2/2**24
    # Multiple and zero roots at the shift as well as on either side.
    for roots in [(0,0,0,1),(1,1,1,1),(0,2,2,3),(0,0,3,4,5)]:
        C=[1]
        for v in roots:
            C=[a-v*b for a,b in zip(C+[0],[0]+C)]
        for h in range(33):
            assert above(C,sum(roots),h,32)==sum(32*v>h*sum(roots) for v in roots)
    for d in range(3,9):
        for M in (3,4,5):
            js=(M,1)
            t=2*M**2/(1+M**4)
            for l in range(M):
                c=price(d,[(0,0),(0,1)],js,(0,l),M)
                h=entropy([(1+t*cos(2*pi*(j/d+l/M)))/d for j in range(d)])
                assert h-1e-12<=float(c)<=h+1/(M*M)+1e-12
    print('Modulus, complex phases, repeated roots and 72 spectral price tests passed')
    L,U,_,_,states=evaluate(3,2,[(0,0),(0,1),(1,0)],(Q(1,2),Q(1,3),Q(1,6)))
    assert L==0 and 1<=U<=Q(1001,1000)
    print('Noncommuting qutrit triple M=2',L,U,'seeds',len(states))
    L,U,_,_,states=evaluate(3,16,[(0,0),(0,1)],(Q(19,20),Q(1,20)))
    x0=1-2*.088204678
    tangent=log2(3)-.1*(log2(3)-H(3,x0))/(1-x0)
    assert 0<L<tangent<U and U-tangent<.001
    print('Qutrit edge M=16 bounds %.9f %.9f, analytic check %.9f'%(L,U,tangent))

if __name__=='__main__':
    assert __debug__
    triple()
    rnd_test()
    edges()
    check_evaluator()
