"""Coefficient test using ordinary generating functions, independent of box.py."""
from fractions import Fraction as F
from math import comb
def values(v,w):
    r=F(4,3)*v
    x=F(4,9)*w
    den=(1-x)*(2*r/9+F(4,9)-x)
    # r,x are fractions
    a=r*(r+F(2,9))*(F(4,9)-x)*(1-x)
    b=F(4,9)*x*(r+F(5,9))*(2*r/9+F(4,9)-x)
    c=(r+F(5,9))**2*den-a-b
    return c, c*c-4*a*b

def coeff(vals,n):
    # P(x)=sum a[k]*binom(x,k), forward differences at zero.
    # Interpolate P(j/n) in x=j, convert to monomials in v, then Bernstein.
    a=[F(0)]*(n+1)
    basis=[F(1)]
    for k in range(n+1):
        for i,f in enumerate(basis):
            a[i]+=vals[0]*f
        vals=[u-t for t,u in zip(vals,vals[1:])]
        basis=[(n*x-k*y)/(k+1) for x,y in zip([0]+basis,basis+[0])]
    return [sum(a[k]*F(comb(i,k),comb(n,k)) for k in range(i+1)) for i in range(n+1)]
def bernstein(idx,n,m):
    mat=[[values(F(i,n),F(j,m))[idx] for j in range(m+1)] for i in range(n+1)]
    return list(zip(*(coeff(row,n) for row in zip(*(coeff(row,m) for row in mat)))))
if __name__=='__main__':
    for idx,n,m in ((0,3,2),(1,6,4)):
        B=bernstein(idx,n,m)
        flat=sum((list(row) for row in B),[])
        assert min(flat)>=0 and B[0][0]>0 and B[n][m]>0
        print("Bernstein",n,m,"nonnegative",len(flat),"zero",flat.count(0),"PASS")
