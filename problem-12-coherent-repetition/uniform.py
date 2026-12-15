"""Rational margin for all Petz parameters, including unequal letter spectra."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from runpy import run_path
bernstein = run_path(str(Path(__file__).with_name('verify.py')))['bernstein']


def gaps(b,tp):
    A=(1+b)**2/4 if tp else b
    M=1-b*b
    D=A-b*b
    L=(1-b)*(1+b-2*A)
    W=(1+b*b-2*A)/2
    V=(1-b)**2/8 if tp else b*(1-b)**2/(2*(1+b))
    h=Q(839,1000) if tp else Q(4,5)
    base=1-2*A+L*h/M
    gain=(L*h/(2*M)+W-V)*6*D/(11*M)
    return [M*M*e for e in (base+D/2+gain,base-V+gain,base+D/2-V,W-V)]


if __name__=='__main__':
    assert Q('0.775')**2>Q(3,5)
    assert sum(Q('2.08')**i/factorial(i) for i in range(13))>(1+Q('.775'))/(1-Q('.775'))
    assert Q(1,3)+Q('1.04')**2/9 < Q(5,11)
    assert (1-Q('.5437'))**2*(1+Q('.5437'))/2 > Q(3,20)
    assert Q(19,20)*(Q(3,40)*Q(19,20)-Q(1,40))>Q(1,25)
    for tp in (False, True):
        lo,hi = (Q(1,3),Q('0.5437')) if tp else (Q(1,2),Q(3,5))
        mins=[min(bernstein(lambda b:gaps(b,tp)[j],lo,hi)) for j in range(4)]
        print('two-Pauli' if tp else 'BB84', 'uniform comparison minima floored in millionths:',
              [int(z*10**6) for z in mins])
        assert min(mins)>Q(1,5000)
