"""Exact rational certificates on prescribed profiles. No numerical flow data."""
from fractions import Fraction as F
from math import comb

def certify_window(n=32768):
    # h=(4+3z)/10, j=z^3/10, z=1-r^2. Integer enclosures at common scale.
    scale = 10**18
    unit = 10*n**6
    def sample(i):
        z = n*n-i*i
        h = (4*n*n+3*z)*n**4
        j = z**3
        return h, j, unit+h+j
    lo,hi = [0]*4,[0]*4
    # Each factor enclosed separately, no smooth error assumption.
    for i in range(n):
        hu,ju,du = sample(i)
        hl,jl,dl = sample(i+1)
        for j,h,D,r,out,upper in ((jl,hl,du,i,lo,False),(ju,hu,dl,i+1,hi,True)):
            nums = (j*unit,h*unit,h*D*n,h*h)
            denom = n**4*D**2
            for k,a in enumerate(nums):
                top = 2*r**(2 if k==2 else 3)*a*scale
                out[k] += (top+(denom-1 if upper else 0))//denom
    ans = [(F(a,scale),F(b,scale)) for a,b in zip(lo,hi)]
    boxes = [(187,189),(10895,10901),(22455,22462),(5467,5473)]
    for label,(L,U),(l,u) in zip(('p','w','Y','V'),ans,boxes):
        print(label,float(L),float(U))
        assert F(l,100000)<L<=U<F(u,100000)
    (pl,pu),(wl,wu),(yl,yu),(vl,vu) = [(F(l,100000),F(u,100000)) for l,u in boxes]
    k,m = F(6,5),F(24,10**6)
    # J <= jmax. A* > a whenever a < J/2 and a(J-a)<Y^2.
    jmax = F('0.517')
    assert (jmax-3*m)**2 > 2*k*(pu+wu)
    assert 2*F('1.1')*(pl+wl)>4*yu**2
    a = F('0.129')
    assert a < yl and a*(jmax-a) < yl**2
    assert (a-2*m)**2 > (2*k)**2*F(3,2)*pu and a > 2*m
    assert wu - 2*vl/k < 10*pl
    # Check existence of scalar slack for Pi=4P, k=1.2 at any allowed m.
    assert wl-2*vu/k > 4*pu
    amin = F('0.210')
    jmin = F('0.491')
    assert amin**2 < 4*k*k*5*pl and jmin**2<2*k*(wl-4*pu)
    assert 2*amin<jmin and amin*(jmin-amin)>yu**2
    print('finite window: 0.5 P < Pi < 10 P, reduced scalar test admits 4 P at k=1.2')

def log12():
    # log 12 = 3 log 2 + log(3/2) using atanh series, positive geometric tail.
    def part(x,n=40):
        s = 2*sum(x**(2*i+1)/(2*i+1) for i in range(n))
        return s, s+2*x**(2*n+1)/((2*n+1)*(1-x*x))
    return tuple(3*x+y for x,y in zip(part(F(1,3)),part(F(1,5))))

def integral(k,j,l):
    # (2/11^(k+1)) int_1^12 (12-v)^k (v-1)^j v^-l dv.
    fixed = coeff = F(0)
    for i in range(k+1):
        for a in range(j+1):
            c = comb(k,i)*comb(j,a)*12**(k-i)*(-1)**(i+j-a)
            power = i+a-l+1
            if power == 0:
                coeff += c
            else:
                fixed += c*(F(12)**power-1)/power
    return sorted(F(2,11**(k+1))*(fixed+coeff*log) for log in log12())

def linear():
    wl,wu = integral(3,1,2)
    vl,vu = integral(3,2,2)
    yl,yu = integral(2,1,1)
    assert 0<wl<=wu and 0<vl<=vu and 0<yl<=yu
    print('linear: w,V,Y',float(wl),float(vl),float(yl))
    print('necessary k threshold',float(2*vl/wu),float(2*vu/wl))
    assert F('4.0121')<2*vl/wu<=2*vu/wl<F('4.0123')
    k,m = F(8),F('0.001')
    a = F('0.155')
    jmax = F('1.245')
    assert 2*k*wl>4*yu**2 and (jmax-3*m)**2 > 2*k*wu
    assert a<yl and a*(jmax-a)<yl**2
    assert a>2*m and (a-2*m)**2 > (2*k)**2*F('0.00009')
    print('linear: nu Pi > 0.00009 conditional on k=8, m<=0.001')

def laminar():
    # Homogeneous steady FENE-P shear with f=2, b=100, lambda S=10 sqrt(2).
    # Check the conformation and dissipation identities at squared shear 200.
    b,f,gsq = F(100),F(2),F(200)
    trace = 3/f+2*gsq/f**3
    assert (b-3)/(b-trace)==f
    # tr(B C B) = f^2 tr C - 6 f + tr(C^-1).
    invtrace = f+f*(2+2*gsq/f**2)/(1+gsq/f**2)
    assert (f*f*trace-6*f+invtrace)/2 == gsq/f
    print('laminar shear: no transverse excess, full work equals relaxation')

if __name__ == '__main__':
    certify_window()
    linear()
    laminar()
