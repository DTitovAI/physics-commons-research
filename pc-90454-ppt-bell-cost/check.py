"""Exact arithmetic for the benchmark. No external packages. Run without -O."""
from math import comb
from fractions import Fraction as R

assert __debug__
D = 124

def logbounds(x):
    # x>=1. Sum 2 atanh((x-1)/(x+1)) with a geometric majorant.
    assert 1 <= x <= 2
    t = (x-1)/(x+1)
    lo = sum(2*t**i/i for i in range(1, 70, 2))
    return lo, lo+2*t**71/(71*(1-t*t))

c = [R(comb(2*i, i)**2, 16**i) for i in range(D+1)]
p = [v*R(2*i+1, 8*(i+1)) for i,v in enumerate(c)]
w = [R(0)]
for j in range(1,D+1):
    w.append(w[-1]+R(1,j*(2*j-1)))
a, b = [], []
for k in range(D+1):
    a.append(sum(p[k-j]*c[j] for j in range(k+1)))
    b.append(sum(p[k-j]*c[j]*w[j] for j in range(k+1)))

def J2(m):
    s = sum(c[i]*m**i/(2*i+2) for i in range(D+1))
    return m*s*s, m*(s+m**(D+1)/(1-m))**2

ln2lo, ln2hi = logbounds(R(2))
def L(m):
    assert R(7,10)<m<R(4,5)
    u,v=logbounds(1/m)
    def S(T):
        return sum(m**(k+1)/(k+1)*(a[k]*(T+R(1,2*k+2))-b[k])
                   for k in range(D+1))
    return (S(2*ln2lo+u/2),
            S(2*ln2hi+v/2)+3*m**(D+2)/(4*(1-m)))

ml,mu = R('0.76303538908'),R('0.76303538909')
assert J2(ml)[1]<R(1,4)<J2(mu)[0]
dl,du = R('0.3495989460'),R('0.3495989461')
assert dl < L(ml)[0]/ln2hi < L(mu)[1]/ln2lo < du
print("J(m)=1/2 bracket: 0.76303538908 < m < 0.76303538909")
print("Dephased formula in ebits: 0.3495989460 < value < 0.3495989461")

n=80
T=10**25
x=[250080768,17110971552,596128591002,13117713681963,
   218074192509439,2684270901510146,30048579680094768,
   228022097751179136,2105370115006067200,9328781956518350848,
   87606196563518717952,181453159555264020480,2301885006226327601152,
   1298458696786801328128,36902505111608669241344,0,
   321501470195171404546048,77713948440764950249472,
   1210507651613520910352384,1608809850246794674438144,
   940150824621162232043821,5800532651573019994424253]
assert len(x)<=n+1 and min(x)>=0 and sum(x)==T
assert 4*sum(k*v for k,v in enumerate(x))==n*T

def coeff(k,i):
    # coefficient of t^i in (3-t)^(n-k)(1+t)^k
    return sum((-1)**(i-j)*3**(n-k-i+j)*comb(k,j)*comb(n-k,i-j)
               for j in range(max(0,i+k-n),min(i,k)+1))

h=[sum(v*coeff(k,i) for k,v in enumerate(x)) for i in range(n+1)]
den=T*2**n
assert sum(h)==den
assert sum(i*v for i,v in enumerate(h))*4==-n*den
M=sum(map(abs,h))
def moment(k,weights):
    return 2**k*sum(comb(i,k)*abs(v) for i,v in enumerate(weights))
assert all(moment(k,h)<=comb(n,k)*M for k in range(n+1))
# Negative control. All mass in the last sector violates the condition.
assert moment(1,[0]*n+[M])>comb(n,1)*M
print("80-copy isotropic block: normalization, mean, transform and 81 inequalities OK")
print("Trace proxy =", M, "/", den)
# 0.320272 = 20017/62500; reduce the exponent product before powering.
assert n*R('0.320272')==R(80068,3125)
assert M**3125 < (den**3125 << 80068)
assert dl-R('0.320272')>R('0.0293269')
print("Isotropic upper rate < 0.320272, gap > 0.0293269 ebits")

# Check the exchangeable Fourier identity with both signs at several weights.
for m in range(1,9):
    for d in range(m+1):
        a0=[sum((-1)**i*comb(d,i)*comb(m-d,j-i)
                for i in range(max(0,j+d-m),min(d,j)+1)) for j in range(m+1)]
        v=[e for e in range(1<<m) if bin(e).count('1')==d]
        trans=[sum((-1)**bin(e&z).count('1') for e in v) for z in range(1<<m)]
        assert all(trans[z]*comb(m,bin(z).count('1'))==
                   a0[bin(z).count('1')]*len(v) for z in range(1<<m))
        assert sum(map(abs,trans))==len(v)*sum(map(abs,a0))
print("Binary Fourier transform and absolute sums, all pure weights through 8 OK")

# Four-variable extension. Exhaustively test type comparisons for small N.
from itertools import product
from math import factorial
for N in range(1,15):
    for k0 in range(N+1):
        for k1 in range(N-k0+1):
            for k2 in range(N-k0-k1+1):
                k=(k0,k1,k2,N-k0-k1-k2)
                s=[R(a,N) for a in k]
                alpha=max(s)
                j=s.index(alpha)
                pm=s[:]
                bound=R(1)
                if alpha>R(1,2):
                    pm=[R(0)]*4
                    pm[j]=R(1,2)
                    if alpha==1:
                        pm[(j+1)%4]=R(1,2)
                    else:
                        for i in range(4):
                            if i!=j:
                                pm[i]=s[i]/(2*(1-alpha))
                    bound=1/(2**N*alpha**k[j]*(1-alpha)**(N-k[j]))
                mass=R(factorial(N))
                for prob,ki in zip(pm,k):
                    mass*=prob**ki/factorial(ki)
                assert sum(pm)==1 and 0<=min(pm) and max(pm)<=R(1,2)
                assert mass*(N+1)**4>=bound
print("PPT product versus Cauchy type bound, N=1,...,14 OK")

# Exact Gaussian-integer grid. The binary negative control has other contacts.
points=[0,1,-1,1j,-1j,2,-2,2j,-2j]
checks=0
for weights in [(1,1,0),(1,2,0),(1,1,1),(1,2,3),(1,0,0)]:
    W=sum(weights)
    other=0
    for t in product(points,repeat=4):
        if sum(sorted(int(abs(z)) for z in t)[-2:])!=2:
            continue
        L=[sum(t)-2*v for v in t]  # twice the transpose map
        assert all(sum(L)-2*v==4*t[i] for i,v in enumerate(L))
        lr=sum(a*b for a,b in zip(L[1:],weights))
        a=W*L[0]+lr
        b=W*L[0]-lr
        norm2=lambda z:int(z.real)**2+int(z.imag)**2
        assert max(norm2(a),norm2(b))<=(4*W)**2
        if norm2(a)==norm2(b)==(4*W)**2 and lr!=0:
            other+=1
        checks+=1
    assert (other>0)==(max(weights)==W)
print("Complex contact grid and binary negative control OK:",checks)


# Independent 40-copy finite kappa certificate in the coordinate order
# of Parentin and Ganardi, Lemma S5.1. T0*B is the unnormalized transform.
from math import comb as choose
n=40
T0=2**n
den0=10**24
x40=[3883552701763812, 136181247755130000, 2421795290069986816, 24633739385720471552, 239018574034768658432, 948456379242213408768, 8412393103310445346816, 9548555787928640421888, 119367945942920064925696, 35214799267958882304000, 483626236069104926775956, 342615399276023810806264]+[0]*29
slack=[20439153583524833287155611565305942106, 11555695161958666534848, 371485342277307266874432, 0, 327160852722058979833376, 0, 1973511276866841522911296, 0, 0, 0, 0, 0, 0, 0, 0, 1123097124025134698747136, 192339029682157558770400, 241481332945254308214912, 0, 0, 386019220274850199144640, 57001004489113752758400, 55981641307296119000014037200757973120, 31850142440897657019238224539793644672, 31386772437076559523616, 11263523208372120392448, 0, 0, 3514113703180506416958845732812203648, 1516548040735467842918912809455309056, 431651225229037570161853468625575168, 256477788701492936587824467151267584, 92035448716359335836569505448246992, 2125476993129655164967439159100864, 7765655985263763958236300551735872, 0, 134137062362001343864415329444320, 10109485615815220784747692009536, 168350875503032895326345198144, 70400226511869633699164409280, 0]
assert len(x40)==len(slack)==n+1
assert min(x40)>=0 and sum(x40)==den0 and min(slack)>=0
X=x40[::-1]  # count of P, as opposed to count of D
assert sum(k*q for k,q in enumerate(X))==30*den0
def B0(v):
    ans=[0]*(n+1)
    for j,amt in enumerate(v):
        if not amt:
            continue
        for k in range(j+1):
            c=amt*(-1)**k*choose(j,k)*3**(j-k)
            for a in range(n-j+1):
                ans[k+a]+=c*choose(n-j,a)
    return ans
raw=B0(X)
major=[abs(v)+e for v,e in zip(raw,slack)]
Y=B0(major)
assert min(Y)>=0 and B0(Y)==[v*T0**2 for v in major]
assert all(v*T0**2<=w for v,w in zip(map(abs,raw),B0(Y)))
assert sum(Y)**3 < (T0*T0*den0)**3*2**40
assert any(2*abs(v)>w for v,w in zip(raw,major))  # halving the majorant fails
print("Direct 40-copy kappa witness (S286) OK. Rate < 1/3")
