"""Finite diagnostics for the proof, using Python's standard library."""
from cmath import exp,pi
from math import sqrt
from itertools import product

def ramp(x,L):return min(1,max(0,x/L))
def phase(x,pos,q,L):return 2*pi*sum(a*ramp(x+i,L) for i,a in zip(pos,q))
def F(pos,q,L):
    # Compute only shifts touching at least one nonconstant ramp factor.
    shifts={j-i for i in pos for j in range(1,L)}
    return sum(0.5*abs(1-exp(1j*phase(x,pos,q,L)))**2 for x in shifts)
def direct(pos,q,L):
    return sum(1-exp(1j*phase(x,pos,q,L)).real for x in range(-max(pos)-1,L-min(pos)+2))
def slices():
    count=0
    peak=0.
    for L,R in product((2,7,13,24,49),(1,2,4,8,16,32,64)):
        for form in (0,1,2,3):
            vals=[]
            for s in range(R,2*R):
                pos,q=[([0,s],[1,-1]),
                       ([-R,0,s,s+R],[1,1,-1,-1]),
                       ([-211,-210,0,s],[1,-1,2,-2]),
                       ([0,s,s+340,s+341],[1,-1,1,-1])][form]
                v=F(pos,q,L)
                assert abs(v-direct(pos,q,L))<1e-9
                vals.append(v)
            ratio=(max(vals)+sum(abs(u-v) for u,v in zip(vals,vals[1:])))/min(R**2/L,L)
            count+=len(vals)
            peak=max(peak,ratio)
    # Negative control. Breaking neutrality across the 210-site inactive gap
    # makes a prediction based on the short 1-site gap alone fail sharply.
    near=F([-211,-210,0,1],[1,-1,2,-2],49)
    far=F([-211,-210,0,1],[1,0,1,-2],49)
    assert far>25*near
    print(f"slices {count}, max scaled variation plus supremum {peak:.7f}")
    print(f"charge-cut control {near:.7f} versus {far:.7f}")

def spin_test():
    # Product of singlets on (0,1),(2,3),... averaged over both translations.
    # Test the pair cost directly on both components with a chiral coupling.
    # The mixed state is not assumed gapped.
    for L in (3,7,12):
        for phi in (0.36,1.1):
            c=-0.25
            j=exp(1j*phi)
            expected=-4*(j*c).real*F([0,1],[1,-1],L)
            explicit=0.
            for origin in (0,1):
                for i in range(-2+origin,L+1,2):
                    angle=2*pi*(ramp(i,L)-ramp(i+1,L))
                    def energy(a):return -(j*exp(1j*a)).real
                    explicit+=0.5*(energy(angle)+energy(-angle)-2*energy(0))
            assert abs(explicit-expected)<1e-11
            assert abs(explicit-expected/2)>0.01
    print("two signs of the twist and adjoint pair checked on 6 dimer examples")

def stress():
    # A bounded Fourier multiplier can have l1 mass of order sqrt(R)
    # on a dyadic shell. Use the Rudin-Shapiro pair recursion.
    a=b=[1]
    for e in range(11):
        R=len(a)
        l2sq=sum((a[i]/sqrt(2*R))**2 for i in range(R))
        assert abs(l2sq-0.5)<1e-10
        for t in (0.0,0.124,0.769,1.9,2.5):
            def trig(u):return abs(sum(v*exp(1j*i*t) for i,v in enumerate(u)))**2
            assert abs(trig(a)+trig(b)-2*R)<1e-6
        if e in (4,7,10):
            val=sum(abs(z) for z in a)/sqrt(2*R)
            print(f"R={R} unit multiplier l1={val:.7f} l2={sqrt(l2sq):.7f}")
        a,b=a+b,a+[-x for x in b]

if __name__=="__main__":
    slices()
    spin_test()
    stress()
    print("PASS")
