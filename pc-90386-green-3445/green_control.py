"""Cross-check via the residual primitive instead of its differentiated lattice sum."""
from flint import arb as A,ctx,fmpq
from fractions import Fraction
ctx.prec=150
def q(s):
    v=Fraction(s)
    return A(fmpq(v.numerator,v.denominator))
def run(c,d,L,R):
    c,d,L,R=map(q,(c,d,L,R))
    e,f=c+L,d-R
    l,r,y=1/f**2,1/e**2,1/c**2
    beta= -2*((l.sqrt()+r.sqrt())/2).log()/(4*(1-y**2)/(r-l)).log()
    gain=beta*y*y-y*((l*r).sqrt()+(beta-1)*(l+r)/2)
    assert gain>0 and c**2+(beta-1)*e*f>0
    N=16384
    low=high=beta
    for h,start,sgn in ((L,e,-1),(R,f,1)):
        if h==0: continue
        ratio=(l/r).sqrt() if sgn<0 else (r/l).sqrt()
        s=A(0)
        for i in range(1,N+1):
            x=1/(start+sgn*(i*h/N))**2
            v=(((x-r)/(x-l)) if sgn<0 else ((l-x)/(r-x))).sqrt()
            assert v<1 and v*ratio<1
            res=2*((ratio*v).atanh()+(beta-1)*v.atanh())
            assert res>0
            s+=res
        low+=q('0.235')*h*(s-res)/N
        high+=q('0.235')*h*s/N
    # Increasing outward residual, hence lower/upper rectangle sums bracket the integral.
    den=1+gain/(2*d.log())
    print('Before correction',low,high)
    print('With gain',low/den,high/den)
    assert low>q('0.67627') and high/den<q('0.67627')
run('5.36931','7.647','.12','.04')
run('7.647','9.89898','.075','0')
