"""Exact local jet check of the nonlinear moment hierarchy in memory.md.

Use data even in theta, independent of the second spatial coordinate near
zero. A smooth spatial cutoff equal to 1 near zero does not alter local jets.
p[n][d] stores the x^d coefficient of the nth complex Fourier moment, real
here. In particular J=(p[1],0). Inputs are nonnegative on the cutoff region
|x| <= 1. The initial moment at order h is +/- x^h/16.
"""
from fractions import Fraction as R
from collections import defaultdict
if not __debug__:
    raise SystemExit("Run with assertions enabled")

def jets(h,sign,order,alignment=True):
    def zero():return defaultdict(dict)
    def plus(out,d,amount):
        if amount:
            out[d]=out.get(d,0)+amount
            if not out[d]: del out[d]
    g=zero()
    g[0]={0:R(1),1:R(1,9)}
    g[1]={0:R(1,7)}
    g[h]={h:R(sign,16)}
    series=[g]
    for j in range(order):
        new=zero()
        prev=series[-1]
        # n changes by at most one from the previous highest order.
        for n in range(h+j+2):
            dst=new[n]
            for d,x in prev[n].items():
                plus(dst,d,-n*n*x/(j+1))
            for l,eta in ((abs(n-1),1),(n+1,-1)):
                for d,x in prev[l].items():
                    if d:plus(dst,d-1,-d*x/(2*(j+1)))
                if n and alignment:
                    for k in range(j+1):
                        for d,x in series[k][1].items():
                            for e,y in series[j-k][l].items():
                                plus(dst,d+e,eta*n*x*y/(2*(j+1)))
        series.append(new)
    return series

def trial(h):
    pos,neg=[jets(h,s,h) for s in (1,-1)]
    assert pos[1][1]!=jets(h,1,1,False)[1][1]
    for j in range(h):
        for n in range(h-j):
            assert pos[j][n]==neg[j][n]
        assert pos[j][h-j]!=neg[j][h-j]
    # All h steps must differentiate in x for a constant at the origin.
    # Two opposite modes and an initial coefficient difference 1/8.
    gap=pos[h][0].get(0,0)-neg[h][0].get(0,0)
    assert gap==R(1,4)*R(-1,2)**h
    return gap

for m in range(4,11):
    main=trial(m)
    early=trial(m-1)
    assert early!=0
    print("mode",m,"density first Taylor gap",main,
          "lower-mode control detected at order",m-1)
