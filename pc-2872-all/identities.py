"""Rational counterchecks of the flight fields and saddle derivative."""
from fractions import Fraction as Q

def test():
    count=0
    for n in range(1,101):
        mu=Q(n,200)
        M=1-mu
        slope=-1+mu**2+M*mu**2*(2-mu)/(1-mu)**2
        assert slope*M==-1+mu+3*mu**2-2*mu**3<=0
    for i in range(-7,8):
        for k in range(1,10):
            u,v=Q(i,7),Q(k,8)
            r=u*u+v*v
            X=u*u-v*v
            if i==0:continue
            # Choose a rational W=1+rho*t satisfying the quadratic relation.
            t=X+(r-X)/31
            rho=2*(t-X)/(r*r-t*t)
            W=1+rho*t
            if rho>Q(1,4) or W<=0: continue
            l=2*X+rho*r*r
            assert W*W==1+rho*l
            H=l*(1+1/(W*W+W))/W**2
            U=(X*l*(1+1/(W+1))-r*r)/(W*W+W)
            assert H==(1-1/W**3)/rho==t*(1/W+1/W**2+1/W**3)
            assert U==(1/W-1+rho*X)/rho**2==t*t*(1/W+Q(1,2))-r*r/2
            for s in (Q(1,18),Q(3,20),Q(17,100)):
                M=1-rho**3/s**2
                if M<Q(1,2):continue
                a,b=Q(k-9,6),Q(3-i,8)
                du=a+s*r*v
                dv=b-s*r*u
                dr=2*(u*du+v*dv)
                j=u*b-v*a
                assert u*dv-v*du==j-s*r*r
                D=2*s*s*M*r*H
                Z=-1+2*s*(j-1)+2*s*s*M*(U-r*r/W**3)
                da=s*r*b+(Z+D)*u
                db=-s*r*a+(Z-D)*v
                z=-1-2*s+3*s*s*r*r+2*s*s*M*(U-r*r/W**3)
                assert da+s*(dr*v+r*dv)==4*s*r*dv+(z+D)*u
                assert db-s*(dr*u+r*du)==-4*s*r*du+(z-D)*v
                count+=1
    assert count>100
    print("PASS 100 scaled saddle derivatives and",count,"rational flight-field identities")
if __name__=='__main__':
    if not __debug__:raise RuntimeError("assertions required")
    test()
