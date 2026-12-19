"""PC-90397. Run with Python 3 and python-flint 0.8.0. No input files."""
from flint import arb, acb, arb_mat, ctx
ctx.prec = 102
pi = arb.pi()
s = arb(2).sqrt()
e = [-2,-1,2,-3,-1,-2,1]
gap = [arb(x) for x in ['1','8.516081535897627','3.917158973666764',
                         '392.4394967144879','113.06757860244585',
                         '576.088620722097']]
scale = arb('16.84418021662405')
L = [arb(1),s,s,2*pi,s,s]
R = arb('1e-11')
def require(pred):
    if not pred:
        raise ArithmeticError('uncertified comparison')

# side k, endpoint j, raw fraction f of that side starting at j.
# mode 'length' for length, 'mass' for the projected squared normal flux.
# b = 1,...,5 differentiates in the relative gap variable at the centre.
def part(k,j,f,mode='length',b=0):
    assert j in (k,k+1) and mode in ('length','mass')
    a = 1 if j == k else -1
    h = gap[k]*f
    def integrand(u,analytic):
        disp = a*h*u**4
        out = acb(scale)
        der = acb(int(k==b))
        for i,v in enumerate(e):
            if i==j:
                # remove u^4 before taking fractional powers
                d = acb(h)
                dd = d*int(k==b)
            else:
                sig = 1 if i<=k else -1
                d = sum(gap[min(i,j):max(i,j)])+sig*disp
                dd = gap[b]*int(min(i,j)<=b<max(i,j))+sig*disp*int(k==b)
            out *= d.pow(arb(v)/4,analytic=analytic)
            if b:
                der += (arb(v)/4)*dd/d
            if i==0:
                t = d
        if mode=='mass':
            return 4*h*u**(3-e[j])/(s*pi*pi*t*t*out)
        return 4*h*u**(3+e[j])*out*(der if b else 1)
    ans=acb.integral(integrand,0,1,rel_tol=1e-21,abs_tol=1e-21)
    require(ans.is_finite() and 0 in ans.imag)
    return ans.real
def side(k,b=0,mode='length'):
    return sum(part(k,j,arb(1)/2,mode,b) for j in (k,k+1))
Y=[side(k)/L[k] for k in range(6)]
J=arb_mat([[side(k,b)/L[k] for b in range(1,6)]+[Y[k]] for k in range(6)])
inv=J.inv()
err=max(abs(y-1).upper() for y in Y)
norm=max(sum(abs(inv[i,j]) for j in range(6)).upper() for i in range(6))
require(err < arb('1e-12') and norm < 32)
require(norm*(err + 32*R**2)<R)
print("Centre max relative residual",err)
print("Inverse Jacobian infinity norm",norm)
print("Brouwer radius",R)
def width(k,j,q):
    return part(k,j,arb(q))/s
# Integrals at the unknown root differ by less than 1 in 10^8 relatively.
def guard(v):
    return v*arb(1,'1e-8')
for k,j,r,l,i,q,left,right,goal in [
        (1,2,'0.5',5,5,'0.05','0.21','0.3','0.07'),
        (2,2,'0.2',4,5,'0.01','0.02','0.04','0.01')]:
    w=guard(width(k,j,r))
    v=guard(width(l,i,q))
    lo=guard(part(k,j,arb(r),'mass'))
    hi=guard(side(l,mode='mass'))
    print('Sides',k,l,'widths',w,v,'partial vs total flux integrals',lo,hi)
    require(arb(left)<w and w<arb(right) and arb(right)<v)
    require(lo>arb(goal) and hi<arb(goal))
    # Compare the *reciprocal* squared gradients, keeping all powers integral
    # by squaring again. At a zero denominator on the upper lip, use its inverse.
    for m,o,p,sgn in [(k,j,r,1),(l,i,q,-1)]:
        for a in range(64):
            z=arb(p)*arb(2*a+1,1)/128
            ds=[]
            for h in range(7):
                d=sum(gap[min(h,o):max(h,o)],arb(0))
                sig=(1 if h<=m else -1)*(1 if o==m else -1)
                ds.append(d+sig*gap[m]*z)
            val=(pi*scale*ds[0])**(4*sgn)
            for h,b in enumerate(e):
                val*=ds[h]**(b*sgn)
            # Lower lip g^2>1/32, upper lip g^2<1/32.
            require(guard(val)<arb(32)**(2*sgn))
print("Pointwise separation on the two initial subarcs certified.")
A=4*scale**2
for i in range(1,7):
    A*=sum(gap[:i])**(arb(e[i])/4)
A*=arb(1,'1e-10')
t=arb(-3).exp()
c=sum(t**j/(j*(1-t**j)) for j in range(1,30,2))
c+=arb(0,2*t**31/(1-t))
D=2/pi*(A/16).log()-16/pi*c
print("D(P)",D,"B(P)",pi*D/2)
require(arb('0.0908092928')<D and D<arb('0.0908092930'))
