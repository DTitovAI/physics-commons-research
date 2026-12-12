"""Alternative proof by direct maximization at each h endpoint and interpolation.
Uses the same multipliers, no import of certificate.py. Standard library, Python 3.9+.
"""
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import json


def interpolation():
    # Interpolate the polynomial at 0,...,6 in a monomial basis.
    a = [[F(k**j) for j in range(7)]+[F(k==j) for j in range(7)] for k in range(7)]
    for j in range(7):
        row = [v/a[j][j] for v in a[j]]
        for i in range(7):
            c = a[i][j]
            a[i] = row if i==j else [x-c*y for x,y in zip(a[i],row)]
    return [row[7:] for row in a]


def couple(Y,Z,A,B,e):
    # max of Y u + Z v - (A u^2 + B v^2 - e u v)
    v = (Z+e*Y/(2*A))/(2*B-e*e/(2*A))
    u = (Y+e*v)/(2*A)
    return (Y*u+Z*v)/2


def audit(dataset, lam):
    convert = interpolation()
    alpha,beta,e = [F(i,10**7) for i in dataset['global']]
    A,B = alpha+3*lam+e,beta+3*lam
    assert A>0 and 4*A*B>e**2
    C = A+B-e
    N = len(dataset['slope'])
    W = 20
    total = 0
    count = 0
    for cell in range(N):
        slope = F(dataset['slope'][cell],10**7)
        assert slope >= 0
        for end in (cell,cell+1):
            y = F(end,2*N)
            T = F(sum(dataset['slope'][:end]),2*N*10**7)
            g,b = [F(dataset[k][end],10**7) for k in ('g','b')]
            for iw in range(W+1):
                L = F(iw,4*W)*slope
                def candidates(h):
                    a = h*h*h
                    Y = y-g*a
                    vert = couple(Y,-T,A,B,e)/a
                    for o in (-L,L):
                        yield vert+couple(F(0),beta*h-b+o,A,B,e)/a-lam/h
                        v = (Y-T)**2+(alpha*(h-1)/2+beta*(h+1)/2-b+o)**2
                        yield v/(4*C*a)-lam*(h+1)/(2*h*h)
                right = F(5,2)
                cap = max(-4*lam/25,*candidates(F(1)),*candidates(right))
                rounded = -((-cap*10**10)//1)
                values = []
                for z in range(7):
                    h = (1+right*z)/(1+z)
                    values.append([(cap-v)*h**3*(1+z)**6 for v in candidates(h)])
                for col in zip(*values):
                    scale = lcm(*(x.denominator for x in col))
                    data = [int(x*scale) for x in col]
                    for row in convert:
                        assert sum(c*x for c,x in zip(row,data)) >= 0
                    count += 1
                total += rounded*(1 if iw in [0,W] else 2)
    print('polynomials',count,'weighted value',F(120*total,4*N*W*10**10))
    return F(120*total,4*N*W*10**10)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    tab = json.loads(Path(__file__).with_name('multipliers.json').read_text())
    assert audit(tab['load'],F(0)) == F(408780802779,250000000000)
    assert audit(tab['friction'],1/(120*F(3497,10**4))) == F(-3323883,200000000000)
