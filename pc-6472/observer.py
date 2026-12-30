"""Affine-distance calculation for PC-6472. Standalone, exact rationals.
This program does not import or replay the scale-factor calculation in check.py.
Truncate every operation in t=h**rho. D=h*d/dh.
"""
from fractions import Fraction as F
from itertools import product

N = 8

def zero(c=0):
    return [F(c)] + [F(0)]*N

def add(*terms):
    return [sum(items,F(0)) for items in zip(*terms)]

def times(c,x):
    return [c*v for v in x]

def prod(*args):
    a = args[0]
    for b in args[1:]:
        z = zero()
        for j,v in enumerate(a):
            if v:
                for k in range(0,N+1-j):
                    if b[k]:
                        z[j+k] += v*b[k]
        a = z
    return a

def deriv(a,r):
    return [r*j*v for j,v in enumerate(a)]

def reciprocal(a):
    b = zero(1/a[0])
    for i in range(1,N+1):
        b[i] = -sum(a[j]*b[i-j] for j in range(1,i+1))/a[0]
    return b

def exponential_derivative(q,initial):
    # f'(t)=q(t)*f(t)/t, with q[0]=0.
    assert not q[0]
    f = zero(initial)
    for j in range(1,N+1):
        f[j] = sum(q[i]*f[j-i] for i in range(1,j+1))/j
    return f

def forces(x,y,r,nu,Lm):
    # Analytic example with rational negative tail Lm. Derive tanh by
    # its Riccati equation, arctan by differentiation, V by dV/dt.
    a,d = (2+Lm)/2,(2-Lm)/2
    k = r*(r+3)/(3*a)
    dx,dy = deriv(x,1),deriv(y,1)
    z = zero()
    for n in range(1,N+1):
        z[n] = k*(dx[n]-prod(dx,z,z)[n])/n
    ell = add(times(a,z),times(d,prod(z,z)))
    xx,yy = prod(x,x),prod(y,y)
    exp = exponential_derivative(times(-1,deriv(xx,1)),1)
    p = times(F(1,100),prod(xx,exp))
    dp = times(F(1,50),prod(x,add(zero(1),times(-1,xx)),exp))
    inv = reciprocal(add(zero(1),yy))
    ar = [F(0)]+[v/i for i,v in enumerate(prod(dy,inv)) if i]
    bx = add(ell,prod(dp,ar))
    by = add(times(2*nu,prod(y,reciprocal(add(zero(1),times(nu,yy))))),prod(p,inv))
    v = exponential_derivative(times(-1,add(prod(dx,bx),prod(dy,by))),3)
    return v,prod(v,bx),prod(v,by)

def affine(x,y,r,nu,Lm,drag=4):
    # A=h G(t), A'=H. Solve A''=-A |dX/dh|^2/2 with A'(0)=1.
    dx,dy = deriv(x,r),deriv(y,r)
    q = add(prod(dx,dx),prod(dy,dy))
    g = zero(1)
    for n in range(1,N+1):
        g[n] = -sum(g[n-i]*q[i] for i in range(1,n+1))/(2*n*r*(n*r+1))
    H = add(g,deriv(g,r))
    V,fx,fy = forces(x,y,r,nu,Lm)
    def kg(dx,f):
        return add(prod(g,g,add(deriv(dx,r),times(-1,dx))),
                   times(drag,prod(g,H,dx)),times(-1,f))
    # Save the Friedmann constraint as a separate test.
    constraint = add(times(3,prod(H,H)),times(F(-1,2),prod(g,g,q)),times(-1,V))
    return kg(dx,fx),kg(dy,fy),constraint,q,H,g

def orbit(r,nu,Lm):
    x,y = zero(),zero()
    x[1] = F(1)
    for n in range(2,N+1):
        fx,fy = affine(x,y,r,nu,Lm)[:2]
        # Diagonal indicial factors at order n.
        L = n*r*(n*r+3)
        x[n] = -fx[n]/(L-r*(r+3))
        y[n] = -fy[n]/(L-6*nu)
    rows = affine(x,y,r,nu,Lm)
    assert not any(any(row) for row in rows[:3])
    # Failure control: retaining proper-time drag 3 after changing
    # clock to null distance loses one term and fails in the FIRST degree.
    assert affine(x,y,r,nu,Lm,drag=3)[0][1] == -r
    return x,y,rows[3],rows[4],rows[5]

def test():
    if not __debug__:
        raise RuntimeError("enable assertions")
    nsol = nkink = wrong = 0
    powers = [F(1),F(5,4),F(3,2),F(7,4),F(2)]
    for r in powers:
        for nu,Lm in product((F(1,97),F(1,3),F(1,2)),(F(5,3),F(7,4))):
            x,y,q,H,g = orbit(r,nu,Lm)
            a,d = (2+Lm)/2,(2-Lm)/2
            k = r*(r+3)/(3*a)
            ell2 = 2*d*k*k
            assert x[2] == 3*ell2/2/(2*r*(2*r+3)-r*(r+3))
            assert y[2] == F(3,100)/(2*r*(2*r+3)-6*nu)
            assert H[1]==0 and H[2]==-r/4
            assert q[2]==r*r and q[3]==4*r*r*x[2]
            # h^2(E-3) = 3h^2(H^2-1) + q. Check two orientations
            # directly for the tuned model and the powers of the leading excess.
            assert not q[0] and not q[1]
            for c in (F(-3,2),F(-1),F(1,17),F(1),F(4)):
                xc = [v*c**i for i,v in enumerate(x)]
                yc = [v*c**i for i,v in enumerate(y)]
                rx,ry,cons,qc,Hc,gc = affine(xc,yc,r,nu,Lm)
                assert not any(rx+ry+cons)
                assert qc[2]==r*r*c*c and Hc[2]==-r*c*c/4
                assert Hc==[v*c**i for i,v in enumerate(H)]
                if r == 1:
                    assert gc[2] == -c**2/12
                    assert gc[3] == -ell2*c**3/24
                    e = add(qc,[F(0)]*2+times(3,prod(Hc,Hc))[:-2])
                    assert e[2] == 3+c*c and e[3] == ell2*c**3
                nsol += 1
            if r==1:
                for incoming in (F(1,101),F(1),F(7,2),F(11)):
                    for outgoing in (F(1,101),F(1),F(7,2),F(11)):
                        for childsign in (-1,1):
                            # parent local coefficient is negative with h increasing outward
                            parent,child = -incoming,childsign*outgoing
                            e0 = q[2]*parent**2,q[2]*child**2
                            e1 = -q[3]*parent**3,q[3]*child**3
                            assert (e0[0]==e0[1]) == (incoming==outgoing)
                            assert (e1[0]==e1[1]) == (incoming==outgoing and childsign==1)
                            assert e1[0]/incoming**3==ell2
                            assert e1[1]/outgoing**3==childsign*ell2
                            if incoming==outgoing and childsign<0:
                                assert e1[0]-e1[1]==2*ell2*incoming**3
                                nkink+=1
                            # Error control: forgetting time orientation selects reflection.
                            if incoming==outgoing:
                                assert ((-e1[0])==e1[1]) == (childsign==-1)
                                wrong+=1
        print("rho",r,"mu",r*(r+3),"leading power in observer density above 3",2*r-2)
    print(nsol,"affine jets to order",N,"including constraint checks")
    print(nkink,"matched energies with reflected slopes detected")
    print(wrong,"cases reject using the outward sign on both halves")
    print("Removing affine acceleration correction fails at order one for all unit seeds")
    # Rational bounds on the tail perturbation in audit.md (sqrt(3)>17/10).
    assert F(37,20)-2*F(3,20)-F(7,40)>0
    Lp=2+F(2,40)
    assert F(19,10)<Lp<F(21,10)
    assert Lp**2/3-1==F(481,1200) != F(1,3)
    print("Distinct action with same normalized rate and remote pressure: w_out",Lp**2/3-1)
    print("Finite checks only. The endpoint selection is proved in observer.md.")

if __name__=="__main__":
    test()
