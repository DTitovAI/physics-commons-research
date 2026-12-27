"""Direct finite Poisson quadrature along two rays. No limit claim."""
import math as m
assert __debug__

def probe(nrad):
    N = 24
    spacing = 128
    r = 2*m.pi/(N*spacing)
    a = 1/32
    nt = 4*nrad
    pts = []
    for i in range(N):
        angle = 2*m.pi*i/N
        cx, cy = (1+4*r)*m.cos(angle), (1+4*r)*m.sin(angle)
        for j in range(nrad):
            x = (j+0.5)/(4*nrad)
            psi = m.exp(-16*x*x/(1-16*x*x))
            weight = a*r**4*psi*x/(4*nrad*nt)
            for k in range(nt):
                t = (k+0.5)*2*m.pi/nt
                pts.append((cx+r*x*m.cos(t),cy+r*x*m.sin(t),weight))

    # Parameter s is normal displacement in units of r. Use the
    # algebraic value of G0/r to avoid cancellation near a zero.
    def quotient(s,h,angle):
        X,Y = (1+s*r)*m.cos(angle), (1+s*r)*m.sin(angle)
        change = m.fsum(w/((X-x)**2+(Y-y)**2+(h*r)**2)**1.5
                        for x,y,w in pts)
        return s+r*(s*s/2-h*h/3)-change/r

    def root(angle):
        lo,hi = 0.,0.1
        assert quotient(lo,0,angle)<0<quotient(hi,0,angle)
        for _ in range(41):
            mid = (hi+lo)/2
            if quotient(mid,0,angle)>0:
                hi = mid
            else:
                lo = mid
        return (lo+hi)/2
    mid,end = [root(theta) for theta in (0,m.pi/N)]
    signs = [quotient(s,1,0) for s in (-1,1)]
    assert mid>100*end>0 and signs[0]<-0.9 and signs[1]>0.9
    print("polar samples",len(pts), "shifts / r and endpoint values of G/r",
          *(format(v,'.6g') for v in [mid,end]+signs))
    return mid,end

coarse,fine = probe(10),probe(20)
assert all(abs(x/y-1)<0.02 for x,y in zip(coarse,fine))
print("two quadratures agree within 2 percent on both shifts")

