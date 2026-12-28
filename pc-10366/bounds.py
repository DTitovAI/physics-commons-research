"""Exact lower and upper values for the Ewald correction and an interval proof."""
from certificate import F, NODES, operators, check_shapes, short_pairs
from collections import Counter
from functools import lru_cache
from itertools import product
from math import factorial

@lru_cache(None)
def gauss(b,x,m=14):
    # Transform of the m-node Gaussian rule of a shape-b gamma variable.
    if b==0:
        return 1/x
    assert b>0 and x>0
    v=F()
    for j in range(m-1,-1,-1):
        v=1/(x+2*j+b-(j+1)*(b+j)*v)
    return v

def stieltjes(b,x):
    l=gauss(b,x)
    u=(1-b*gauss(b+1,x))/x
    assert 0<l<=u
    return l,u

@lru_cache(None)
def U(a,x):
    if a<=1:
        return stieltjes(1-a,x)
    return tuple((1+(a-1)*r)/x for r in stieltjes(2-a,x))

def weights():
    r=operators(NODES)[1][0]
    n=len(NODES)
    A=[-z/2 for z in r[:n]]
    B=[-z/2 for z in r[n:]]
    assert min(A)>0 and B[0]<0
    assert sum(max(0,B[j])/(NODES[j]-NODES[0]) for j in range(1,n))<A[0]
    return A,B

def out(x,upper):
    scale=10**16
    return F(-((-x*scale)//1) if upper else (x*scale)//1,scale)

def functional(a,weights):
    A,B=weights
    total=[F(),F()]
    for x,c,d in zip(NODES,A,B):
        # Derivative in x from the incomplete-gamma recurrence.
        lo,hi=sorted(c*r+d*((x-a)*r-1)/x for r in U(a,x))
        total[0]+=out(lo,False)
        total[1]+=out(hi,True)
    return total

def Bcurve(t,w):
    a=F(3,4)
    return [l+r for l,r in zip(functional(a+t,w),functional(a-t,w))]

def pi_check():
    def arc(q,n):
        return sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    assert F('3.14159265358')<16*arc(5,10)-4*arc(239,5)
    assert 16*arc(5,11)-4*arc(239,4)<F('3.14159265360')

@lru_cache(None)
def exp_upper(x):
    # Reciprocal of a partial sum of exp(x), rounded upwards.
    v=F(1)
    for k in range(104,0,-1):
        v=1+x*v/k
    return out(1/v,True)

def shells():
    # Return first the FCC and then the BCC terms.
    root=F('1.2599210499')
    assert root**3>2
    lcd=F('3.14159265358')
    layers=[]
    for index,c in enumerate([lcd/root**2,lcd/(2*root)]):
        q=F(int(c*10**10),10**10)
        assert 1<q<=c
        cnt=Counter()
        for v in product(range(-5,6),repeat=3):
            if not any(v):
                continue
            if index==0 and sum(v)%2:
                continue
            if index==1 and len({j%2 for j in v})!=1:
                continue
            cnt[sum(j*j for j in v)]+=1
        layers.append([(k*q,n,exp_upper(k*q)) for k,n in sorted(cnt.items())])
    # Outside the enumerated cube use exp(-m^2) on shell m >= 6.
    assert 2*(24*36+2)*exp_upper(F(36)) < F(1,10**12)
    return layers

def lattice(t,layers):
    upper=F(1,10**12)
    for h,col in zip([t,-t],layers):
        for x,n,z in col:
            upper+=out(n*z*U(F(3,4)+h,x)[1]/2,True)
    return upper

def all_bounds():
    pi_check()
    check_shapes()
    short_pairs()
    w=weights()
    L=shells()
    grid=[F(j,80) for j in range(61)]
    data=[(*Bcurve(t,w),lattice(t,L)) for t in grid]
    # The increments are between real-space and reciprocal-space kernels.
    gain=F('0.00000034')
    worst=ratio=F(0)
    for j,(low,high,up) in enumerate(data):
        worst=max(worst,up-low-gain)
        if j+1<len(data):
            far=low if j==0 else 2*low-data[j-1][1]
            cell=max(up-low,data[j+1][2]-far)-gain
            worst=max(worst,cell)
            denom=3/(F(9,4)-4*grid[j]**2)-max(up,data[j+1][2])
            assert denom>0
            ratio=max(ratio,cell/denom)
        if j in (0,20,60):
            print('delta',str(grid[j]),'L lower',str(low),'lattice upper',str(up))
    print('uniform error upper',str(worst))
    assert worst < F('0.003917')
    print('relative error upper',str(ratio))
    assert ratio<F('0.00306')
    coulomb=data[20][0]+F('0.00000040')-F(3,2)
    print('Coulomb lower',str(coulomb))
    assert coulomb > -F('1.4481058')
    assert data[20][2]-F(3,2)<-F('1.4442307')
    print('PASS exact shape, packing and range checks')

if __name__=='__main__':
    assert __debug__
    all_bounds()
