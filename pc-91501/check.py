"""Recompute the finite certificate with C++17 (clang++ or g++) and Python 3."""
from fractions import Fraction as F
from math import factorial, comb, isqrt
from pathlib import Path
import subprocess, shutil, tempfile

def need(b):
    if not b:
        raise ArithmeticError('certificate check failed')

def sep():
    # Simple enclosures by integer square root, precision 10^-21.
    p = 10**21
    def root(a):
        k = isqrt(a.numerator*p*p // a.denominator)
        return F(k,p),F(k+1,p)
    l,h = root(F(2))
    def radii(y):
        return (root(y+2+l)[0],root(y+2+h)[1]),(root(y+2-h)[0],root(y+2-l)[1])
    def der(y):
        (a,b),(c,d) = radii(y)
        return F(8,9)-1/a-1/c,F(8,9)-1/b-1/d
    lo,hi = F(0),F(8)
    need(der(lo)[1]<0<der(hi)[0])
    for _ in range(48):
        mid = (lo+hi)/2
        if der(mid)[0]>0:
            hi = mid
        else:
            need(der(mid)[1]<0)
            lo = mid
    lb = -F(9,2)+8*lo/9-2*sum(x[1] for x in radii(hi))
    ub = -F(9,2)+8*hi/9-2*sum(x[0] for x in radii(lo))
    need(F('-10.691607') < lb <= ub < F('-10.691606'))
    print('separable energy in [-10.691607, -10.691606]')

def certify(report):
    U,D,Q,K = 2**27,15,2500,510
    a = F(17221,Q)
    w = [F(9,16)**d/factorial(d) for d in range(D+1)]
    need(sum(t*8**i for i,t in enumerate(w)) < 91)
    lines = iter(report.splitlines())
    h = comb(D+8,8)
    need(next(lines) == f'size 7 {h} {7*h}')
    tag,step,total,top = next(lines).split()
    need(tag=='step' and int(step)==K)
    T,t = int(total),int(top)
    need(0 < T <= K*4*U*8**D and 0 < t <= 4*U*8**D)
    r = m = e = 0
    for d in range(D+1):
        j,z,x,u = map(int,next(lines).split())
        need(j==d and x>=0 and u>=0)
        r += w[d]*z
        m += w[d]*x
        e += w[d]*u
    need(next(lines,None) is None and m>0)
    c = 1-F(K*91,2*U)-w[D]*T*F(9,2)/(U*(D+a))
    err = (e/(16*Q)+w[D]*t*F(9,2))/U
    low,high = r/(16*m)-D,a+err/c
    need(c > F('0.99681') and err < F('0.00016953'))
    need(F('6.888397') < low <= high < F('6.888571'))
    need(F('-10.691607')+F(9,2)+low > F('0.696790'))
    need(F('-10.691606')+F(9,2)+high < F('0.696965'))
    print('previous top sum',T,'final top',t)
    print('conditional overlap > 0.99681, residual < 0.00016953')
    print('physical energy in [-11.388571, -11.388397]')
    print('gap in [0.696790, 0.696965], width 0.000175')

if __name__ == '__main__':
    sep()
    cc = shutil.which('clang++') or shutil.which('g++')
    if not cc:
        raise RuntimeError('requires a C++17 compiler with signed 128-bit integers')
    exe = Path(tempfile.mkdtemp(prefix='ap8-'))/'iterate'
    src = Path(__file__).with_name('iterate.cpp')
    subprocess.run([cc,'-std=c++17','-O3','-Wall','-Wextra',str(src),'-o',str(exe)],check=True)
    result = subprocess.run([str(exe)],check=True,capture_output=True,text=True)
    print(result.stdout,end='')
    certify(result.stdout)
