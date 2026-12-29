"""Rational Bernstein proof for Theorem 3, using the real quadratic ring from slack.py."""
from math import comb
from slack import Quadratic, S1, S2, bernstein, positive
from fractions import Fraction as F
# l=(1,s,r), omega=2t. Use powers of the first two formal variables only.
s=Quadratic(S1)
r=Quadratic(S2)
w=Quadratic(0,1)
l=[Quadratic(1),s,r]
f=s+r+s*r-r*r
A=1+s*s+r*r
J=[[3*int(i==j)-1 for j in range(3)] for i in range(3)]
H=[[(4+w+2*w*int(i==2))*l[i]*l[i]*int(i==j)-w*l[i]*l[j]
       for j in range(3)] for i in range(3)]
# H is four times the diagonal-subspace matrix before projection by K.
def projected(i,j):
    return sum(J[i][a]*H[a][b]*J[b][j] for a in range(3) for b in range(3))
def data(poly):
    coeff=poly.coefficients()
    assert all(k==0 and v==0 for i,j,k,v in coeff)
    return {(i,j):pair for (i,j,_,_),pair in coeff.items()}
def on_box(poly,box,n):
    # Substitute s=(a+(b-a)x)/n and r=(c+(d-c)y)/n
    # and multiply by n**(degree_s+degree_r).
    deg=tuple(map(max,zip(*poly)))
    a,b,c,d=box
    power={}
    for (i,j),(m,h) in poly.items():
        q=n**(sum(deg)-i-j)
        for u in range(i+1):
            z=q*comb(i,u)*a**(i-u)*(b-a)**u
            for v in range(j+1):
                z2=z*comb(j,v)*c**(j-v)*(d-c)**v
                g,k=power.get((u,v),(0,0))
                power[u,v]=g+z2*m,k+z2*h
    cs=bernstein(power,deg)
    return len(cs) if all(positive(pair) for pair in cs.values()) else 0
def certify(poly,box=(88,100,45,65),n=100,depth=0):
    size=on_box(poly,box,n)
    if size:return 1,size,depth
    if depth>=12:raise ArithmeticError((box,n))
    a,b,c,d=box
    xs=(2*a,a+b,2*b)
    ys=(2*c,c+d,2*d)
    out=[certify(poly,(xs[i],xs[i+1],ys[j],ys[j+1]),2*n,depth+1) for i in range(2) for j in range(2)]
    return sum(z[0] for z in out),sum(z[1] for z in out),max(z[2] for z in out)
def certify_edge():
    # From d <= 3*17/5000, using q in (.5615,.562), t in (1.28,1.281).
    b=3*F(17,5000)
    assert (2+F(128,100))/4*F(12,100)**2>b
    assert (1+F(128,100))*F(7,100)**2>b
    assert F(5615,10000)*F(94,100)-F(7,100)>F(45,100)
    assert F(562,1000)+F(7,100)<F(65,100)
    assert 180000*7==875*20*72 and 180000*17==612*5000
    P=180000**2
    total=0
    for i,j in [(0,1),(0,2),(1,2)]:
        v=projected(i,j)
        for kind,C in [('off',-6*v),('diag',3*(9*(4+w)*l[i]*l[j]+v))]:
            # C=72*c_j. g=180000*(7*c_j/20-17/5000).
            g=875*C-612
            p=w*((P//5000)*4983*A-(P//2)*w*f)+g*g*r*(s-r)
            a=certify(data(g))
            b=certify(data(p))
            print('pair',i+1,j+1,kind,'g',a,'F',b)
            total+=a[1]+b[1]
    print("Edge test all coefficients on leaves positive:",total)
if __name__=='__main__':certify_edge()
