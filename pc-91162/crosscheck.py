"""Independent floating-point optics check with exact parabolic facets.
This tests a finite layout, not the value of the limiting function.
"""
from math import asinh,exp,hypot,log,sinh,tanh

T = log(2)
def d(t):
    return 2*exp(-t)


def parabola(t0,t1,s0,u):
    # Excess path length A is constant on a point-target parabola.
    r0 = asinh(d(t0)*sinh(s0)/(d(t0)+u))
    A = (d(t0)+u)*exp(-r0)
    def graph(t):
        x = 2-d(t)
        f = 6-((d(t)+u)**2-A**2)/(2*A)
        p = (d(t)+u)/A
        s = asinh((6-f)/d(t))
        return x,f,p,s
    return t0,t1,graph,u,A


def check(N):
    # The two high pieces need beam drift because their s intervals overlap.
    a,b = .10,.55
    first = parabola(a,a+.25/N,1.32+.35/N,2/N)
    second = parabola(b,b+.24/N,1.32+.40/N,0)
    intervals = [(0,a),(first[1],b),(second[1],T)]
    low = []
    s = 1.0
    for l,r in intervals:
        low.append(parabola(l,r,s,0))
        s -= r-l
    facets = [low[0],first,low[1],second,low[2]]
    assert len(facets)<=N and all(A[1]==B[0] for A,B in zip(facets,facets[1:]))
    error = 0
    for i,(l,r,graph,u,A) in enumerate(facets):
        for j in range(1,32):
            t = l+(r-l)*j/32
            x,f,p,s = graph(t)
            slope = (p*p-1)/(2*p)
            assert 0<f<6 and slope>0
            assert abs(x+(6-f)/slope-2-u)<1.e-12
            assert abs(hypot(2+u-x,6-f)+f-6-A)<1.e-12
            assert graph(r)[1] > f+slope*((2-d(r))-x)
            for cl,cr,cg,_,_ in facets[i+1:]:
                signs = set()
                for v in (cl,(cl+cr)/2,cr):
                    X,F,_,S = cg(v)
                    height = f+slope*(X-x)
                    assert abs(height-F)>1.e-11
                    signs.add(height>F)
                    sigma = asinh((6-height)/d(v))
                    predicted = N*u*tanh(s)*(1/d(v)-1/d(t))
                    error = max(error,abs(N*(sigma-s)-predicted))
                assert len(signs)==1
    z = first[2](a+.1/N)[3]
    assert second[2](second[1])[3]<z<second[2](b)[3]
    # A point-aimed ray starting at this same z hits the second facet.
    assert error<6/N
    return error


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without optimization")
    errors = [check(N) for N in (100,1000,10000)]
    assert all(x>8*y>0 for x,y in zip(errors,errors[1:]))
    print("Five-facet parabolic examples and zero-drift negative control passed.")
    print("Scaled transport errors below 6/N for N = 100, 1000, 10000.")
