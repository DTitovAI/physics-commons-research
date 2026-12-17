"""Exact check of the piecewise affine cube deformation in proof.md."""
from math import isqrt
from fractions import Fraction as Q

X = (1600,1900,2200,2600,3100,3700,4400,5200,6100,7100,8200,9100,9600,10000)
Y = (0,492,943,1505,2167,2922,3769,4707,5737,6859,8074,9057,9600,10000)
M = 10000

def root(n):
    d = 10**16
    j = isqrt(n*d*d)
    assert j*j <= n*d*d < (j+1)**2
    return Q(j,d), Q(j+1,d)

def compute(y):
    assert len(y)==len(X) and y[0]==0 and X[-1]==y[-1]==M
    lo = hi = Q(4*X[0]**2,M*M)
    s,t = root(2)
    assert (2*M-X[0])**2>2*M*M
    for a,b,u,v in zip(X, X[1:], y, y[1:]):
        assert 0 < a < b and 0 <= u < v and u<=a and v<=b
        h,w=b-a,v-u
        f=min(Q(1),max(Q(0),Q((2*M-a)*h-u*w,h*h+w*w)))
        dist2=(2*M-a-f*h)**2+(u+f*w)**2
        assert dist2>=2*M*M, ("side ball",a,b,f,dist2)
        l,r=root(h*h+w*w)
        lo+=(8*(a+b)*l+4*s*h*(u+v))/(M*M)
        hi+=(8*(a+b)*r+4*t*h*(u+v))/(M*M)
    return lo,hi

if __name__=="__main__":
    lo,hi=compute(Y)
    gain=12*root(2)[0]-hi
    assert gain>Q(6914,10**6) and Q(16963648,10**6)<lo<=hi<Q(16963649,10**6)
    print("obstacle checks: core and",len(X)-1,"complete segments")
    print("rational upper bound:",hi)
    print("perimeter in (16.963648,16.963649), gain > 0.006914")
    print("axial interface per directed contact:",2*Q(X[0],M)**2)
