"""Outward rational enclosures of the injection centroid and spectral constants."""
from fractions import Fraction as Q
from math import isqrt, factorial
if not __debug__: raise SystemExit("Enable assertions")
B=10**36
def down(x): return Q((x*B).__floor__(),B)
def up(x): return Q((x*B).__ceil__(),B)
def root_inv(n):
    i=isqrt(B**2//n)
    return Q(i,B), Q(i+1,B)
def bracket(name,l,h,expect):
    assert Q(expect)<l<=h<Q(expect)+Q(1,10**len(expect.split('.')[1])),name
    print(name,'in',expect,'to +1 last place')
def main():
    N=23
    # z = exp(-1/9)
    series=lambda m:sum(Q(-1,9)**k/factorial(k) for k in range(m+1))
    zlo,zhi=down(series(25)),up(series(24))
    lo,hi=[Q(1)],[Q(1)]
    for _ in range(2*N*N):
        lo.append(down(lo[-1]*zlo))
        hi.append(up(hi[-1]*zhi))
    # Union bound on the two excluded directions.
    tail=4*(1+2*zhi/(1-zhi))*hi[(N+1)**2]/(1-zhi**(2*N+3))
    assert tail<Q(1,10**23)
    counts={}
    for i in range(-N,N+1):
        for j in range(-N,N+1):
            n=i*i+j*j
            if n: counts[n]=counts.get(n,0)+1
    g={n:v for n,v in counts.items() if n<=9}
    assert g=={1:4,2:4,4:4,5:8,8:4,9:4}
    assert sum(g[n]*n for n in g)==136
    l,u=zip(*(root_inv(n) for n in range(1,2*N*N+1)))
    zl=sum(c*lo[n] for n,c in counts.items())
    zh=sum(c*hi[n] for n,c in counts.items())+tail
    rl=down(sum(c*lo[n]*l[n-1] for n,c in counts.items())/zh)
    rh=up((sum(c*hi[n]*u[n-1] for n,c in counts.items())+tail)/zl)
    bracket('r',rl,rh,'0.47041769451855')
    bracket('injection wavenumber',1/rh,1/rl,'2.125770')
    assert u[4]<rl and rh<l[3]
    pl,ph=Q(1,2)-rh,Q(1,2)-rl
    dl,dh=rl-u[4],rh-l[4]
    tl,th=(pl+dl)/(ph/4+dh/5),(ph+dh)/(pl/4+dl/5)
    bl,bh=(tl/4-1)*pl,(th/4-1)*ph
    bracket('tau',tl,th,'4.38556555')
    bracket('beta',bl,bh,'0.00285147952')
    assert (1-th/5)*dl>Q('0.00285') and rl-u[9]>bh
    # A,B are the excess and deficit for flat per-mode spectra.
    al=sum(g[n]*(l[n-1]-rh) for n in g if n<5)
    ah=sum(g[n]*(u[n-1]-rl) for n in g if n<5)
    cl=sum(g[n]*(rl-u[n-1]) for n in g if n>=5)
    ch=sum(g[n]*(rh-l[n-1]) for n in g if n>=5)
    bracket('A',al,ah,'3.18341479')
    bracket('B',cl,ch,'1.20142745')
    bracket('shape threshold',al/ch,ah/cl,'2.64969373195')
    ave_lo=sum(g[n]*l[n-1] for n in g)/28
    ave_hi=sum(g[n]*u[n-1] for n in g)/28
    bracket('monotone floor',1-rh/ave_lo,1-rl/ave_hi,'0.13079245264')
    bracket('coarse upper', (1-rh)/(1-l[9]),(1-rl)/(1-u[9]),'0.77450103873')
    assert rh/(rl-u[9])<Q('3.051')
    b=Q(136,32)*Q(1,4)**4/Q('3.14')
    assert b/(1-b)<Q('0.00532')
    print('Disk relative constant < 0.00532 at radius 1/4')
    print('All rational interval checks passed')
if __name__=='__main__':main()
