"""Finite diagnostics, standard Python 3, independent of the analytic proof."""
import math
import cmath
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("run without -O")

# Work with rows (a,b*sqrt(3)). Check the tight frame exactly.
directions=[(F(1),F(0)),(F(-1,2),F(1,2)),(F(-1,2),F(-1,2))]
assert sum(a*a for a,b in directions)==3*sum(b*b for a,b in directions)==F(3,2)
assert sum(a*b for a,b in directions)==0
assert all(a*a+3*b*b==1 for a,b in directions)
assert all(a*a+b*b-a*b==1 for a,b in [(1,0),(0,1),(-1,-1)])
assert F(1,3)*(1-F(1,4))==F(1,4)
print("frame and squeezed covariance identities passed")
pi=math.pi
print("three-entropy minimum %.12f"%(1.5*math.log(2*pi*math.e/math.sqrt(3))))

# Mixed examples demonstrating actual infinite mean energy.
# A standard coherent wavepacket displaced by j^2 has energy j^4/2 above vacuum.
# Normalize the weights j^-2. The expected number in these finite mixtures diverges.
for n in [10,100,1000]:
    z=sum(j**(-2) for j in range(1,n+1))
    w=[j**(-2)/z for j in range(1,n+1)]
    mean=sum(p*(j**4)/2 for j,p in enumerate(w,1))
    mixing=-sum(p*math.log(p) for p in w)
    assert mean>n**3/12 and mixing<2
    print("mixture %d   mean number %.3f   mixing entropy %.6f"%(n,mean,mixing))

# Check the full heat derivative pointwise, before averaging over translations.
# F(w) = A + B*w + C*w^2/sqrt(2) in the Bargmann convention.
root=math.sqrt
angles=[0,2*pi/3,4*pi/3]
K=2400
step=16/K
grid=[]
for j in range(K):
    x=-8+(j+.5)*step
    grid.append((x,root(2)*x,(2*x*x-1)/root(2),math.exp(-x*x)/root(pi)))

def evaluate(t,z,coeff):
    A,B,C=coeff
    r=math.exp(-t/2)
    f0=A+z*B+C*z*z/root(2)
    f1=r*(B+root(2)*C*z)
    f2=r*r*C
    q=abs(f0)**2+abs(f1)**2+abs(f2)**2
    total=0.0
    current=0.0
    lower=0.0
    for th in angles:
        phase=cmath.exp(-1j*th)
        a,b,c=f0,f1*phase,f2*phase**2
        h=J2=J=M=X=X2=mass=0.
        for x,u,v,gauss in grid:
            f=a+b*u+c*v
            p=abs(f)**2*gauss
            j=(f.conjugate()*root(2)*(b+2*x*c)).imag*gauss
            if p>0:
                h-=p*math.log(p/q)
                J2+=j*j/p
            J+=j
            M+=x*j
            X+=x*p
            X2+=x*x*p
            mass+=p
        assert abs(step*mass/q-1)<1e-12
        total+=h*step
        current+=J2*step-(J*step)**2/q
        lower+=(M*step-X*step*J*step/q)**2/(X2*step-(X*step)**2/q)
    return total,current,lower

def test(t,z,coeff):
    h,v,w=evaluate(t,z,coeff)
    d=.0005
    def ev(dt,dz):
        return evaluate(t+dt,z+dz,coeff)[0]
    time=(ev(d,0)-ev(-d,0))/(2*d)
    heat=math.exp(-t)*(sum(ev(0,s*d) for s in [1,-1,1j,-1j])-4*h)/(4*d*d)
    print("t %.2f  Lh %+.8f   -qV %+.8f   qW %.8f   error %.3g"%(t,time+heat,-v,w,abs(time+heat+v)))
    assert w>=-1e-9 and v>=w-1e-9
    assert abs(time+heat+v)<3e-5
    return abs(time+heat/2+v)

test(.65,.2+.5j,(1,0,0))
errors=[test(t,z,b) for t,z,b in [
    (.7,.5+.2j,(.5,.5j,root(.5))),
    (1.2,-.41+.52j,(.7j,.5,root(.26))),
    (.9,.4-.5j,(.4,.8j,root(.2)))]]
assert max(errors)>.01
print("wrong half-strength heat term detected")
