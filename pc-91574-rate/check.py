"""Exact certificate for the bound 0.5100. Use python-flint 0.9.0 with assertions on."""
assert __debug__
from flint import fmpz_mpoly_ctx, fmpz_poly, fmpq_poly,fmpq as F
from math import factorial
t=fmpq_poly([0,1])
l=F(6,25)
def b(j):
    return (1+l*F(j,j+1))/(4**j*factorial(j)**2)
def interval(g,a,b,depth=0):
    # test (1+t)^d g((a+b*t)/(1+t))
    co=g.coeffs()
    s=0
    for i,c in enumerate(co):
        s+=c*(a+b*t)**i*(1+t)**(len(co)-1-i)
    if all(v>=0 for v in s.coeffs()):return 1,depth
    y=(a+b)/2
    assert g(y)>=0 and depth<18, (a,b,float(g(y)),depth)
    i,j=interval(g,a,y,depth+1)
    u,v=interval(g,y,b,depth+1)
    return i+u,max(j,v)
C=[97,198225,-3933962,23536446,20932916,-99394776,121363533,-67340063,14637584]
H=fmpq_poly([0]+C)/10**7
Q=sum(b(i)*(6*(1-t))**i*t**(3-i) for i in range(4))
print('imag',interval(H*Q**2-t**6,F(0),F(1)),flush=True)
for L in [22,23]:
    T=fmpq_poly([(-1)**j*b(j) for j in range(L+1)])
    for a,c,k in [(0,6,1120),(6,100,1022)]:
        print(L,a,c,interval(1-(1+F(k,1000)*t)*T**4,F(a),F(c)),flush=True)
def J(n,m):
    return sum(F((-1)**j*5**(2*j+n),factorial(j)*factorial(j+n)) for j in range(m+1))
a,h=J(0,23),J(0,22)
c,d=J(1,23),J(1,22)
E=10*max(abs(a/20-d),abs(h/20-c))**2+10*F(401,400)*max(abs(a),abs(h))**2
assert E**2*(1+l)**4*F(1032,1000)<1
print('Energy tail starting at 10: OK')
ctx=fmpz_mpoly_ctx.get(('p','q'))
p,q=ctx.gens()
def step(a,k,rev):
    # Split nonnegative axis into [0,1] and [1,infinity].
    # Reverse its coefficients and send z to 1+2z, or just send it to 1+2z.
    assert a
    u=int(a.degrees()[k])
    rows={}
    for ix,co in a.terms():
        i,j=ix[k],ix[1-k]
        rows.setdefault(j,[0]*(u+1))[u-i if rev else i]=co
    d={}
    for j,row in rows.items():
        w=fmpz_poly(row)(fmpz_poly([1,2]))
        for i,v in enumerate(w.coeffs()):
            if v:d[(j,i) if k else (i,j)]=v
    return ctx.from_dict(d)
def cert(a,depth=0):
    assert a
    if all(v>0 for v in a.coeffs()):return 1,depth
    if a(1,1)<0 or depth>=26:raise ValueError(depth,a.degrees(),sum(x<0 for x in a.coeffs()))
    b,c=cert(step(a,depth%2,True),depth+1)
    d,e=cert(step(a,depth%2,False),depth+1)
    return b+d,max(c,e)
# Denominator of R_j is (1+q) D, plus a positive numerical factor.
M=(1+p)*(2+p+q)
D=M
r=p*q*(3+p+q)
L=C[0]*r
d=10**7
for j,cf in enumerate(C[1:],1):
    U=(1+p)**2*(2+p+q)
    r=2*j*U*r-p*(p+2)*((1+p)*(2+p+q)*r.derivative(0)-r*((2*j-1)*(2+p+q)+j*(1+p)))
    L=2*j*U*L+cf*r
    D*=U
    d*=2*j
D*=d
print('R ready',L.degrees(),D.degrees(),flush=True)
P=p*(p+2)
Q=q*(q+2)
V=300*(1+q)**2+51*P
for k in [1120,1022]:
    B=1000*P+6*k*Q
    A=51*Q*B*D**2-1000*V*L**2
    E=P*A**2-4000*B*L**2*D**2*V**2
    for name,f in [('A',A),('E',E)]:
        if k==1120:a=f.compose(p+q,q)
        else:a=f.compose(p,p+q)
        print(name,k,a.degrees(),sum(v<0 for v in a.coeffs()),flush=True)
        print(cert(a),flush=True)

# An independent rational check of the averaged polynomial via partial fractions.
# At tan(theta)=h x use beta integrals to evaluate E[(a^2/(a^2+6))^j].
from math import comb
def av(h,j):
    if j==0:return F(1)
    m=j-1
    return h*sum(F(comb(m,k)*factorial(2*k)*factorial(2*(m-k)),
                   4**m*factorial(k)*factorial(m-k)*factorial(m))*h**(2*k)
                 for k in range(j))
count=0
for i in range(1,31):
    h=F(1,1+i)
    moments=[av(h,j) for j in range(len(C)+1)]
    W=[sum((-1)**k*comb(j,k)*moments[k] for k in range(j+1))
       for j in range(len(C)+1)]
    for j in range(1,32):
        if i==j:continue
        T=F(6*j*(j+2),i*(i+2))
        r=F(j,1+j)
        x=F(0)
        for z,c in enumerate(C,1):
            r=(T*W[z]-6*r)/(T-6)
            x+=c*r
        assert x/10**7==F(L(i,j),(1+j)*D(i,j))
        count+=1
print('Independent partial fraction checks:',count)
