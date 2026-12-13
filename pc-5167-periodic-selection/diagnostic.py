"""Independent midpoint quadrature in label space for two triangular input waves."""
from math import floor

m=0.5
l=0.94
b=-1.06

# Each initial wave has mean base and half-range amp.
def primitive(t,base,amp):
    s=t-m*floor(t/m)
    d=min(s,m-s)
    return base*t + amp*(-d+2*d*d/m)*(1 if s<=m/2 else -1)

def by_inverse(fun,y):
    lo,hi=-32.,32.
    assert fun(lo)<y<fun(hi)
    for j in range(52):
        a=(lo+hi)/2
        if fun(a)>y: hi=a
        else: lo=a
    return (lo+hi)/2

# Integrate the positive-level indicator in the lifted mass coordinate.
def active(t,base,amp,c,sig,a):
    def one(s):
        p=min(m/4*(1+(a-base)/amp),m/2)
        p=max(0.,p)
        v=max(p,min(s,m-p))
        return c*(v-p)+sig*(primitive(v,base,amp)-primitive(p,base,amp))
    n=floor(t/m)
    return n*one(m)+one(t-n*m)

def A(y):return primitive(y,1.,0.04)
def B(y):return primitive(y,-1.,0.03)
def U(y):return A(y)-b*y
def V(y):return l*y-B(y)
def exact(t,x):
    xi=by_inverse(lambda s:A(s)-B(s-t),x)
    return U(xi),V(xi-t)

def solve(t,x,n):
    step=0.12/n
    p=x-b*t
    q=x-l*t
    for _ in range(12):
        i=by_inverse(U,p)
        j=by_inverse(V,q)
        a1=a2=0.
        for k in range(n):
            a=l+step*(k+0.5)
            z=b+step*(k+0.5)
            a1+=active(j,-1.,0.03,l,-1,z)/(l-z)**2
            a2+=active(i,1.,0.04,-b,1,a)/(a-b)**2
        p=x-b*t+(l-b)*step*a1
        q=x-l*t-(l-b)*step*a2
    return p,q

def run():
    pts=[(-0.37,0.01),(0.27,0.119),(1.9,-0.86),(0.,0.),(3.5,2.25),(0.48,1.25)]
    def norm(v,w):return max(abs(i-j) for i,j in zip(v,w))
    for t,x in pts:
        p,q=exact(t,x)
        assert norm(exact(t+m,x-m),(p,q-(l+1)*m))<1e-12
    print("Cycle and drift sign checked at six points, including negative lifts.")
    vals=[]
    for n in (48,192,768):
        err=max(norm(exact(t,x),solve(t,x,n)) for t,x in pts)
        assert err < 0.5/n**2
        print("Label cells per family",n,"maximum error below",format(0.5/n**2,'.3g'))
        vals.append(err)
    assert vals[2] < vals[1]/8 < vals[0]/64
    print("The coarse-to-fine error ratios exceed eight. This is a numerical diagnostic.")

if __name__=="__main__":
    run()
