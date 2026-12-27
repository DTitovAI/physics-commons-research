"""Integer enclosures for two theta cells at beta=128. Standard library only."""
from math import isqrt, factorial
from fractions import Fraction as F
assert __debug__
D=10**150
P=10**170
K=9
def ceil(a,b):
    return -((-a)//b)
def arctan(q):
    # Each signed term is rounded down. The next term is positive and <1/P.
    L=sum(((-1)**j*P)//((2*j+1)*q**(2*j+1)) for j in range(160))
    assert 321*q**321>P
    return L,L+161
a,b=arctan(5)
c,d=arctan(239)
piL,piU=16*a-4*d,16*b-4*c
def decay(hlo,hhi,m):
    # exp(-pi*h/m), inside [l/D,(l+2)/D].
    x=piL*hlo//(P*m)
    y=ceil(piU*hhi,P*m)
    assert 0<x<=y<=5*P
    L=U=P
    u=v=P
    for j in range(1,221):
        u=u*x//(P*j)
        v=ceil(v*y,P*j)
        L+=u
        U+=v
    assert 2*5**221*P<factorial(221)
    U+=1
    l=D*P//U
    assert (l+2)*L>=D*P
    return l,l+2
def powers(l,u,k):
    out=[(D,D)]
    for _ in range(k):
        a,b=out[-1]
        out.append((a*l//D,ceil(b*u,D)))
    return out
def test(hlo,hhi,bounds):
    tab=powers(*decay(hlo,hhi,1),K*K)
    assert tab[1][1]*12<D and max(b-a for a,b in tab)<500
    weights=[(j,(-1)**(j*(j-1)//2)*tab[j*j][0]) for j in range(-K,K+1)]
    assert 4*sum(abs(a) for j,a in weights)<5*D
    coeff={0:D}
    vals=[]
    for m in range(1,129):
        tmp={}
        for i,a in coeff.items():
            for j,b in weights:
                tmp[i+j]=tmp.get(i+j,0)+a*b
        coeff={i:a//D for i,a in tmp.items()}
        if m not in (64,128):continue
        e=m*F(5,4)**(m-1)*(F(10001,D)+F(4,12**100))
        err=ceil(D*e.numerator,e.denominator)
        u=powers(*decay(hlo,hhi,m),m*m//4)
        lo=hi=0
        for r in range(-m//2,m//2):
            dl,du=u[r*r]
            assert dl>0
            n=abs(coeff[r])
            lo+=D*max(0,n-err)**2//du**2
            hi+=ceil(D*(n+err)**2,dl**2)
        assert 0<lo<=hi
        vals.append((lo,hi))
    (x,X),(y,Y)=vals
    # Q^2=S64^4/(64 h S128^2).
    L=F(x**4*P,64*hhi*D**2*Y**2)
    U=F(X**4*P,64*hlo*D**2*y**2)
    assert 0<L<=U and F(bounds[0],1000)**2<L and U<F(bounds[1],1000)**2
    print('Q strictly between',bounds[0], 'and',bounds[1], 'in thousandths')
r=isqrt(3*P*P)//2
assert 4*r*r<3*P*P<4*(r+1)**2
test(r,r+1,(68,70))
test(3*P//2,3*P//2,(102,103))
