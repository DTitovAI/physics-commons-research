"""Integer polynomial and infinite-tail certificate. Python 3, standard library."""
from math import isqrt, comb
from fractions import Fraction as F

S = 10**30
N = 62
O = (-1,0)
roots = [(1,0),(0,1),(-1,-1)]
def require(b):
    if not b:
        raise ArithmeticError("failed certificate")

# x + y omega
def mul(a,b):
    x,y=a
    u,v=b
    return x*u-y*v, x*v+y*u-y*v
def conj(a):
    return a[0]-a[1],-a[1]
def size(a):
    x,y=a
    return x*x+y*y-x*y
def plus(a,b,t=1):
    return a[0]+t*b[0],a[1]+t*b[1]
def div(a,n):
    return tuple((x+n//2)//n for x in a)
def diag(r):
    return r[0]+1,r[1]
def sign(r):
    return 1 if sum(r)%3==2 else -1
def dest(r,d):
    return plus(r,d,-sign(r))
def add(a,b,t=1):
    for r,x in b.items():
        a[r]=plus(a.get(r,(0,0)),x,t)
    return a
def put(a,r,x):
    a[r]=plus(a.get(r,(0,0)),x)
def trim(v):
    return {r:x for r,x in v.items() if x!=(0,0)}
def norm(v,j=0):
    return sum((abs(x)+abs(y))*(1+abs(r[0]+1)+abs(r[1]))**j for r,(x,y) in v.items())
def check_inverse():
    # 3/5 times the unit off-diagonal, divided by the target diagonal.
    D=10**6
    def weight(r):
        return 0 if r==O else (3*D**2+5*isqrt(size(diag(r))*D**2)-1)//(5*isqrt(size(diag(r))*D**2))
    worst=0
    for i in range(-10,11):
        for j in range(-10,11):
            r=i,j
            if not (i+j)%3 or r==O or size(diag(r))>=25:
                continue
            col=0
            for d in roots:
                u=dest(r,d)
                if u!=O:
                    col+=weight(u)*sum(weight(dest(u,f)) for f in roots)
            worst=max(worst,col)
    require(100*worst <= 91*D*D)
    print("squared iteration norm, near columns <=", worst, "/", D*D)
def off(v,star):
    # Coefficient of alpha after layer similarity
    a={}
    for r,x in v.items():
        for d in roots:
            z=mul(conj(d) if star else d,x)
            s=sign(r) if star else -sign(r)
            put(a,dest(r,d),(s*z[0],s*z[1]))
    return trim(a)
def W(v):
    a={}
    for r,x in v.items():
        for d in roots:
            s=-sign(r)
            put(a,dest(r,d),(s*x[0],s*x[1]))
    return trim(a)
def scalar(v):
    # Fourier coefficients of P* h - 3
    a=add({},v,-3)
    for d in roots:
        for f in roots:
            if d==f:
                continue
            g=plus(d,f,-1)
            y=mul(conj(g),conj(g))
            factor=div(y,size(g))
            require(mul(factor,g)==conj(g))
            for r,x in v.items():
                put(a,plus(r,g),mul(factor,x))
    return trim(a)
def deleted_solve(rhs,base):
    # t=alpha/(3/5). Build candidate polynomial, checked separately.
    result=[]
    for n in range(N+1):
        d=add({},rhs[n] if n<len(rhs) else {},5)
        if n:
            add(d,off(result[-1],False),-3)
        v={O:(S,0)} if base and n==0 else {}
        for r,x in d.items():
            if r!=O:
                v[r]=div(mul(x,conj(diag(r))),5*size(diag(r)))
        result.append(trim(v))
    return result
def apply(u,star):
    # Exact numerator of 5 A u or 5 B u
    p=[{} for _ in range(len(u)+1)]
    for n,v in enumerate(u):
        for r,x in v.items():
            d=diag(r)
            z=mul(x,conj(d) if star else d)
            put(p[n],r,(5*z[0],5*z[1]))
        add(p[n+1],off(v,star),3)
    return [trim(x) for x in p]
def residual(v,rhs,j):
    a=apply(v,False)
    for n,b in enumerate(rhs):
        add(a[n],b,-5)
    for b in a:
        b.pop(O,None)
    return sum(norm(b,j) for b in a)
def pair(v,w):
    # Bilinear form after layer similarity. Real part times two.
    data=[0]*(len(v)+len(w)-1)
    for n,f in enumerate(v):
        for m,g in enumerate(w):
            a,b=(f,g) if len(f)<=len(g) else (g,f)
            for r,x in a.items():
                if r in b:
                    e,h=mul(x,b[r])
                    data[m+n]+=sign(r)*(2*e-h)
    return data
def verify_negative(c,den,margin):
    # Translate to center 586/600, enclose radius 3/600.
    n=len(c)-1
    z=[sum(c[i]*comb(i,j)*586**(i-j)*600**(n-i) for i in range(j,n+1)) for j in range(n+1)]
    upper=z[0]+sum(abs(z[j])*3**j for j in range(1,n+1))
    print("real coefficient upper, in millionths", -((-upper*10**6)//(600**n*den)))
    require(F(upper,600**n*den)<-margin)
def main():
    check_inverse()
    u=deleted_solve([],True)
    z=[W(v) for v in u]
    bz=apply(z,True)
    b2z=apply(bz,True)
    t=[W(v) for v in bz]  # scale 5 S
    x=deleted_solve(t,False)
    r1=residual(u,[],1)
    r2=residual(x,t,0)
    print("residual numerators",r1,r2,"denominators",5*S,25*S)
    print("trial norm ceilings",*[sum(norm(a) for a in v)//scale+1
              for v,scale in [(u,S),(z,S),(bz,5*S),(b2z,25*S),(t,5*S),(x,5*S)]])
    require(r1*10**18<5*S and r2*10**18<25*S)
    for v,scale in [(u,S),(z,S),(bz,5*S),(b2z,25*S),(t,5*S),(x,5*S)]:
        require(sum(norm(a) for a in v)<1000*scale)
    first=[-a for a in pair(bz,b2z)]
    left=pair([scalar(v) for v in z],bz)
    right=pair(t,x)
    second=[10*left[i]-(right[i] if i<len(right) else 0) for i in range(len(left))]
    require(len(left)>=len(right))
    verify_negative(first,2*125*S*S,F(1,50))
    verify_negative(second,2*25*S*S,F(1))
    print("All tests passed.")
if __name__=="__main__":
    main()
