"""Numerical cross-check by the inverse spectral branches. Standard library only."""
from math import pi,sqrt,atan,tanh

def inverse(A, free, n):
    # Exchange p and a integration using p_j(a)^4 = integral_0^p_j 4p^3 dp.
    ans=0
    for i in range(n):
        p=(i+0.5)/n
        h=sqrt(1-p*p)
        w=p if free else p*tanh(3*p)
        base=atan(w/h)
        for j in range(3):
            first=(j*pi/2+base)/h
            ans+=p**3*max(A*A-first*first,0)
    return 3*ans/(n*A**3)

for A,free in [(3.75,False),(4,True),(4.5,True)]:
    a=inverse(A,free,16384)
    b=inverse(A,free,65536)
    if abs(a-b)>1e-7 or ((b<0.147) if A==4.5 else (b>=0.147)):
        raise ArithmeticError('inverse-branch comparison')
    print('line' if free else 'b=3','A',A,'numerical mean %.7f'%b)
print('Diagnostic quadrature only. Use verify.py for rigorous inequalities.')
