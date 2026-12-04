"""Make a high-precision trial polynomial. Its validity is checked separately."""
import json
from pathlib import Path
import mpmath as mp

mp.mp.dps=90
a=mp.mpf(1)/8
N=57
den=10**28


def solve(x):
    c=x
    for _ in range(18):
        q=1+4*a*c*(1-c*c)*(1-a*c**3)
        A=mp.sqrt(q)
        Xc=(1-2*a*c**3)*(1+6*a*c-8*a*c**3)/A
        c-=(c*A-x)/Xc
    return 4*a*c*(1-a*c**3)/((1+mp.sqrt(1+4*a*c*(1-c*c)*(1-a*c**3)))*(1-2*a*c**3)**2)


def main():
    theta=[mp.pi*(j+mp.mpf('.5'))/N for j in range(N)]
    u=[solve(mp.cos(t)) for t in theta]
    cheb=[(2 if k else 1)*sum(v*mp.cos(k*t) for v,t in zip(u,theta))/N for k in range(N)]
    prev=[mp.mpf(1)]
    cur=[mp.mpf(0),mp.mpf(1)]
    coeffs=[mp.mpf(0)]*N
    coeffs[0]=cheb[0]
    for k in range(1,N):
        for j,c in enumerate(cur):
            coeffs[j]+=cheb[k]*c
        nxt=[mp.mpf(0)]+[2*c for c in cur]
        for j,c in enumerate(prev):
            nxt[j]-=c
        prev,cur=cur,nxt
    z=[str(int(mp.nint(c*den))) for c in coeffs]
    Path(__file__).with_name('geodesic-polynomial.json').write_text(
        json.dumps(dict(a='1/8',denominator=den,coefficients=z),indent=2)+'\n')
    error=max(abs(mp.polyval(list(reversed(coeffs)),mp.mpf(k)/500)-solve(mp.mpf(k)/500))
              for k in range(-500,501))
    print('diagnostic sampled maximum residual',mp.nstr(error,10))


if __name__=='__main__':
    main()
