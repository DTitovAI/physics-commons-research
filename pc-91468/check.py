"""Run with Python 3.9+, SymPy and mpmath. No files or network needed."""
import sympy as s
import mpmath as mp

z, T, n, N, q, w = s.symbols('z T n N q w')
# q stands for z^(2j) and T for z^(2n). p,d in D are doubled.
def summed(p,d,i,two):
    u = T*z**(-2*i)/q if two else q
    v = z**d*(q**2 if two else 1)
    form = ((1+z**p)*(1+v)*u*z**2-z**p-v-u**2*v*z**(p+4)).expand()
    assert sum(form.coeff(q,k)*q**k for k in range(-2,3)).expand()==form
    return sum(form.coeff(q,k)*(
        (1-T**k*z**(2*k*(1-i)))/(1-z**(2*k)) if k else n+1-i
    ) for k in range(-2,3))

S=0
for a in [-1,1]:
    for b in [-1,1]:
        i=1+(a+b)//2
        S+=sum(sign*summed(x,y,i,kind) for sign,x,y,kind in [
            (1,b,0,0),(1,a,2+b+a,1),
            (1,a,0,0),(1,b,2+a+b,1),
            (-1,b,0,0),(-1,a,2+b,1),
            (-1,a,a,0),(-1,b,b,0)])
K0=(-3*N/(2*(z+1)**2)+(N+3)/(2*(z-1)**2)
    +3*(2*N-1)/(4*(z+1))+(2*N+3)/(4*(z-1))
    +1/(z**2+1)+1/(z-1)**3)
K1=-z*(z+1)/(z-1)**3
K2=(4*n+7+(n+1)*(z**2-4*z)-(n-3)/(z-1)**2
    +3*(2*n+1)/(2*(z+1)**2)-9*(4*n+3)/(4*(z+1))
    -(12*n-11)/(4*(z-1))-1/(z**2+1)+1/(z-1)**3)/z**2
assert s.cancel(S*z**2/(1-z**2)**2-K0.subs(N,2*n+1)-z*T*K1-z**2*T**2*K2)==0
print('exact generating identity in n, T, z: OK')
def cut(K):
    return s.series(K.subs({z:s.exp(-w/2), n:(N-1)/2}),w,0,4).removeO().expand()
p1,p2=map(cut,[K1,K2])
assert p1==16/w**3-w/240+w**3/12096
assert s.expand(p2-(-8/w**3-2*N/w**2+1/(2*w)+N/6-3*w/160+11*N*w**2/480)).as_coeff_exponent(w)[1]==3
print('Laurent terms through degree two: OK')
# Dirichlet multipliers for the three unshifted zeta functions
u=s.symbols('u')
d=[-2**(u-1),N*(2**(u+1)-6),2**(u-1)-s.Rational(5,2)+2**(1-u)]
assert [a.subs(u,0) for a in d]==[-s.Rational(1,2),-4*N,0]
assert [a.diff(u).subs(u,0)/s.log(2) for a in d]==[-s.Rational(1,2),2*N,-s.Rational(3,2)]
def shifted(p,b):
    total=0
    for k in range(-3,3):
        ratio=(s.prod(u+j for j in range(k)) if k>=0 else 1/s.prod(u-j for j in range(1,1-k)))
        total-=p.coeff(w,k)*s.diff(ratio*b**(-u-k),u).subs(u,0)
    return total
target=(s.log(2)-1)*N**3/3+N*(s.Rational(1,2)-s.log(N)/3)+1/(240*N)
assert s.expand_log(shifted(p1,N/2)+shifted(p2,N)-target,force=True).expand()==0
print('Mellin shift terms through inverse N: OK')
# Arithmetic on reported intervals only. No recomputation of the lattice probabilities.
mp.mp.dps=55
v=mp.log(2)
Z=mp.diff(mp.zeta,-1)
constant=mp.diff(mp.zeta,-2)/2-3*v/4
print('explicit constant',mp.nstr(constant,25))
G={0:mp.mpf(0),-.5:mp.log(mp.barnesg(.5))}
for i in range(2,300):
    t=(i-1)/2
    G[t]=G[t-1]+mp.loggamma(t)
def D(k,a,b):
    return G[k+1]+G[k+a+1]+G[k+b+1]+G[k+a+b+1]-G[a]-G[b]-G[2*k+a+b+2]
def block(n,a,b):
    m=int(n-1-a-b)
    return sum(D(j,a,0)-D(j,a,a)-D(j,b,b)+D(m-j,a,2*j+1+a+b)
               +D(m-j,b,2*j+1+a+b)-D(m-j,a,2*j+1+b) for j in range(m+1))
for n,mid in [(32,'-0.5350271364835'),(64,'-0.5350540887295')]:
    N=2*n+1
    B=(v-1)*N**3/3-N*mp.log(N)/3+(.5+v/6+4*Z)*N
    residual=sum(block(n,a,b) for a in [-.5,.5] for b in [-.5,.5])-B
    print('n',n,'explicit residual',mp.nstr(residual,17),'inferred mixed midpoint',mp.nstr(mp.mpf(mid)-residual,9))
# Check the new F crossing independently against beta integrals and Gram-Schmidt.
# Use low degrees to avoid a badly conditioned double-precision moment test.
mp.mp.dps=80
count=0
for a in (mp.mpf('-.5'),mp.mpf('.5')):
    for B in [mp.mpf(0),mp.mpf('.5'),mp.mpf('2.5'),mp.mpf(9)]:
        moments=[mp.beta(a+1+i,B+1) for i in range(15)]
        fm=[v*(mp.digamma(B+1)-mp.digamma(a+B+2+i)) for i,v in enumerate(moments)]
        def pair(x,y,mu):
            return mp.fsum(c*d*mu[i+j] for i,c in enumerate(x) for j,d in enumerate(y))
        pol=[]
        for l in range(8):
            z=[mp.mpf(0)]*l+[mp.mpf(1)]
            for y in pol:
                u=pair(y,z,moments)
                for j in range(len(y)):z[j]-=u*y[j]
            norm=mp.sqrt(pair(z,z,moments))
            pol.append([t/norm for t in z])
            for k in range(l):
                h=l-k
                Dk=2*k+a+B+1
                cross=-mp.sqrt(Dk*(Dk+2*h))/(h*(Dk+h))
                for j in range(k+1,l+1):
                    cross*=mp.sqrt(j*(j+a)/((j+B)*(j+a+B)))
                assert abs(cross-pair(pol[l],pol[k],fm))<mp.mpf('1e-45')
                count+=1
print('independent beta log-moment crossings within 1e-45:',count)
