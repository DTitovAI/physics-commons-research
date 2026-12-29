"""Algebra controls for (18)-(19). Run with assertions enabled."""
from decimal import Decimal as D, localcontext
import itertools
assert __debug__
# Coarse replacement input and Jensen decomposition. Finite laws with a radial M
# constant on two angular pairs. No dynamical or stationarity claim about these laws.
with localcontext() as ctx:
    ctx.prec=55
    def normalize(seq):
        t=sum(seq)
        return [D(x)/t for x in seq]
    def project(f):
        return [(f[i]+f[i+1])/2 for i in (0,2) for j in range(2)]
    def entropy(f):
        return -sum(x*x.ln() for x in f)
    def div(f,h):
        return sum(x*(x/y).ln() for x,y in zip(f,h))
    def sym(f,h):
        return sum((x-y)*(x/y).ln() for x,y in zip(f,h))
    M=normalize([3,3,1,1])
    ref=normalize([4,3,3,1])
    test=0
    rejected=0
    for a in itertools.product([1,2,4,9],repeat=4):
        f=normalize(a)
        g=[(2*x+y)/3 for x,y in zip(f,ref)]
        def mean(e):
            return (2*e(f)+e(ref))/3
        input_direct=sum((x-y)*y.ln() for x,y in zip(M,g))
        input_bal=entropy(g)-entropy(M)-div(M,g)
        if abs(input_direct-entropy(g)+entropy(M)-div(M,g))>D("1e-25"): rejected+=1
        assert abs(input_direct-input_bal)<D('1e-50')
        assert abs(input_bal+sym(g,M)-sum((x-y)*x.ln() for x,y in zip(M,g)))<D('1e-50')
        scatter=sum((x-y)*y.ln() for x,y in zip(project(g),g))
        assert abs(scatter+sym(g,project(g)))<D('1e-50')
        gap=mean(lambda h:sym(h,M))-sym(g,M)
        assert gap>D('1e-30')
        assert mean(lambda h:sym(h,project(h)))-sym(g,project(g))>=-D('1e-50')
        test+=1
    print('entropy and angular averaging tests',test)
    assert test==rejected==256
    print("old sign rejected in",rejected,"cases")
