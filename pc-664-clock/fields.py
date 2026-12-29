"""Independent phase, marginal and conditional-energy diagnostics. Standard library."""
from math import sin, pi, cos
from itertools import product, combinations
from localcheck import histories, head
import model as m

def pop(x):
    return bin(x).count('1')

def inspect(n,w):
    L=n+3
    xs,inc,d,delta=histories(n,w)
    steps,phase=0,0
    main={}
    tests=0
    # Use the orientation with S at zero.
    for x,p,a in zip(xs,inc,delta[1:]+delta[:1]):
        if x[0]=='S' and x[head(x)] in ('F','G'):
            data=[v for v in x if v in m.D]
            X,Y=[sum(int(v[col])<<i for i,v in enumerate(data)) for col in (1,2)]
            main[X,Y,x[head(x)],head(x)]=(steps,phase)
        steps+=int(a<=0)
        phase+=p
    for (X,Y,t,j),(b,f) in main.items():
        b0,f0=main[X,0,'F',1]
        assert b-b0==(n+5)*Y-pop(Y)+(0 if t=='F' else n+2-j)
        assert (f-f0==sum(pop(v) for v in range(Y))
                +sum(((X>>i)&1)*(Y>>(i+1)) for i in range(n))
                +pop(Y%2**(j-1) if t=='F' else Y))
        tests+=1
    print('L,w',L,w,'all rooted scan identities',tests)
    return tests

def edges():
    from cmath import exp
    beta=.374
    # This test does not assume a filled arc is optimal.
    for L in (7,8,9,10,11,12,13):
        n=L-3
        grid=[(L-1)*.07/L+2*pi*j/L for j in range(L)]
        c=[2*cos(x+beta) for x in grid]
        for k in range(1,L):
            values=[sum(c[j] for j in J) for J in combinations(range(L),k)]
            a=2*sin(pi*k/L)/sin(pi/L)
            assert max(values)<=a+1.e-9 and min(values)>=-a-1.e-9
            assert max(values)>=a*cos(pi/L)-1.e-9 and -min(values)>=a*cos(pi/L)-1.e-9
    print('all fixed-k real projections checked at L=7..13')
    for L in [60,600,6000,60000]:
        lo,rlo=min(((L-k-2*sin(pi*k/L)/sin(pi/L))/L,k/L) for k in range(3,L+1))
        hi,rhi=max(((L-k+2*sin(pi*k/L)/sin(pi/L))/L,k/L) for k in range(3,L+1))
        assert abs(rlo-2/3)<=2/L and abs(rhi-1/3)<=2/L
        assert abs(hi-2/3-3**.5/pi)<2/L**2 and abs(hi+lo-1)<1e-12
        print('q=1 L',L,'kinetic envelopes: %.9f %.9f'%(lo,hi))
    for L in (48,480,4800):
        k=L//2
        scale=2/sin(pi/L)/L
        # Round desired centers on an arbitrarily offset grid.
        def current(sign):
            h=2*pi/L
            start=0.134/L+h*(k-1)/2+beta
            angle=start+h*round((sign*pi/2-start)/h)
            return .5-scale*cos(angle),scale*sin(angle)
        data=[current(j) for j in (-1,1)]
        assert all(abs(e-.5)<=3/L for e,_ in data)
        assert abs(data[1][1]-data[0][1]-4/pi)<6/L**2
        print('L',L,'two energy densities and currents',*(('%.7f %.7f'%row) for row in data))

def pulse():
    for L in (30,60,120,240):
        n=L-3
        y=L*L
        def r(y):return (n+5)*y-pop(y)
        assert r(y-10)+1+L<r(y)-L and r(y+10)>r(y)+L
        assert y+10 < 2**(n//2)
        print('L',L,'left/right rank buffers',r(y)-r(y-10),r(y+10)-r(y))
if __name__=='__main__':
    assert sum(inspect(n,w) for n in range(2,5) for w in range(n+1))==2*sum((n+1)*4**n for n in range(2,5))
    edges()
    pulse()
