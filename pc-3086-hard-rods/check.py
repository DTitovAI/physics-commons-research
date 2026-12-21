"""Independent finite identities for the rod chain. No extrapolation proves the theorem."""
import cmath
from math import sin,cos,pi,log,exp,sqrt,fsum
from itertools import combinations

def det(A):
    if not A:
        return 1.
    return sum((-1)**j * x * det([row[:j]+row[j+1:] for row in A[1:]])
               for j,x in enumerate(A[0]))

def spectra(L,N):
    starts=list(combinations(range(L-1),N))
    starts=[v for v in starts if all(y-x>1 for x,y in zip(v,v[1:]))]
    M=L-N
    physical=[tuple(y+k for k,y in enumerate(v)) for v in combinations(range(M),N)]
    assert starts==physical
    ks=[pi*(m+1)/(M+1) for m in range(M)]
    energies=[]
    cols=[]
    for modes in combinations(ks,N):
        E=sum(2-2*cos(t) for t in modes)
        col=[det([[sqrt(2/(M+1))*sin((x+1-i)*t) for t in modes]
                  for i,x in enumerate(v)]) for v in starts]
        for i,v in enumerate(starts):
            action=2*N*col[i]
            for j,w in enumerate(starts):
                if sum(abs(y-x) for x,y in zip(v,w))==1:
                    action-=col[j]
            assert abs(action-E*col[i])<2.e-12
        assert abs(sum(z*z for z in col)-1)<2.e-12
        for prev in cols:
            assert abs(sum(x*y for x,y in zip(prev,col)))<2.e-12
        energies.append(E)
        cols.append(col)
    assert len(cols)==len(starts)
    return starts,energies,cols

def field(cols,starts,site,word):
    m=[word[v.index(site)] if site in v else 0 for v in starts]
    return [[sum(x*y*z for x,y,z in zip(ci,cj,m)) for cj in cols] for ci in cols]

def finite(L,beta,t,P):
    partition=tilted=0.
    for N in range(L//2+1):
        v,E,U=spectra(L,N)
        partition+=2**N * sum(exp(-beta*e) for e in E)
        M=L-N
        dist=[1.]
        scale=exp(-P*M)
        for j in range(1,M+1):
            w=2*exp(-P-beta*(2-2*cos(pi*j/(M+1))))
            scale*=1+w
            dist=[(x+w*y)/(1+w) for x,y in zip(dist+[0.],[0.]+dist)]
        tilted+=scale*dist[N]
    assert abs(partition*exp(-P*L)-tilted)<1.e-11
    print("L",L,"partition",round(partition,9),"tilt residual",format(abs(partition*exp(-P*L)-tilted),".2g"))
    v,E,U=spectra(L,2)
    weights=[exp(-beta*e) for e in E]
    p=[w/sum(weights) for w in weights]
    ids=range(len(p))
    A=field(U,v,4,[1,1])
    B=field(U,v,2,[1,1])
    def evolution(A):
        return [[A[i][j]*cmath.exp(1j*t*(E[i]-E[j])) for j in ids] for i in ids]
    def comm(A,B):
        return [[sum(A[i][k]*B[k][j]-B[i][k]*A[k][j] for k in ids)
                 for j in ids] for i in ids]
    def regular(K):
        return sum(sqrt(p[i]*p[j])*abs(K[i][j])**2 for i in ids for j in ids)
    At=evolution(A)
    K=comm(At,B)
    mean=sum(p[i]*K[i][i] for i in ids)
    deriv=0j
    for i in ids:
        for j in ids:
            logmean=p[i] if abs(E[i]-E[j])<1.e-12 else (p[i]-p[j])/(beta*(E[j]-E[i]))
            deriv+=1j*(E[i]-E[j])*At[i][j]*B[j][i]*logmean
    assert abs(deriv+1j*mean/beta)<1.e-12
    assert regular(K)>=abs(mean)**2>1.e-12
    # A crude imaginary-time multiplier bound in this sector.
    spin=evolution(field(U,v,4,[1,-1]))
    spin2=field(U,v,2,[1,-1])
    mult=exp(beta*(max(E)-min(E))/4)
    cs=regular(comm(spin,spin2))
    assert regular(K)<=16*mult**4*cs
    print("two-rod sector, Kubo residual %.3g, |mean|^2 %.9g, C_n %.9g, C_S %.9g"%(
        abs(deriv+1j*mean/beta),abs(mean)**2,regular(K),cs))

def thermo(T):
    m=4096
    grid=[(i+.5)*2*pi/m-pi for i in range(m)]
    w=[2*exp(-(2-2*cos(k))/T) for k in grid]
    l,h=0.,2.
    for _ in range(50):
        P=(l+h)/2
        if P>fsum(log(1+t*exp(-P)) for t in w)/m:
            h=P
        else:
            l=P
    f=[t/(exp(P)+t) for t in w]
    r=fsum(f)/m
    a=1+r
    # Differentiate pressure in log fugacity implicitly.
    var=fsum(t*(1-t) for t in f)/m
    assert 0<r<1 and var>0
    print("T %.4g P %.8f r %.8f 2a %.8f physical susceptibility %.8f"%(T,P,r,2*a,var/a**3))
    return P,a

def moving(T,P,a,n):
    # Periodic free kernels on a fine momentum mesh. Gaussian rather than compact test.
    # The omitted image terms of the Gaussian become exponentially small in n.
    m=128*n
    k=[2*pi*i/m for i in range(m)]
    e=[2-2*cos(x) for x in k]
    f=[2/(exp(P+y/T)+2) for y in e]
    width=.23
    center=1.05
    value=0j
    for j in range(-400,401):
        q=2*pi*j*n/(m*a)
        if abs(q)*width>7:
            continue
        w=2*pi*width**2*exp(-(q*width)**2)*cmath.exp(1j*q*center)
        value+=w*sum(f[i]*(1-f[(i+j)%m])*cmath.exp(1j*n*(e[i]-e[(i+j)%m]))
                     for i in range(m))
    value*=n/(m*m*a**4)
    limit=sqrt(pi)*width*fsum(t*(1-t)*exp(-((center-2*a*sin(x))/(2*width))**2)
                                for x,t in zip(k,f))/(a**3*m)
    print("n %d free covariance %.8f %+.8fi, limit %.8f"%(n,value.real,value.imag,limit))
    return abs(value-limit)


def physical_volume(L,T,P,a):
    # Compute canonical weights of all sectors with exactly L physical sites.
    # A compressed-box grand-canonical variance by itself is different.
    weights=[]
    for N in range(L//2+1):
        M=L-N
        probabilities=[1.]
        normalizer=-P*M
        for j in range(1,M+1):
            w=2*exp(-P-(2-2*cos(pi*j/(M+1)))/T)
            normalizer+=log(1+w)
            probabilities=[(x+w*y)/(1+w) for x,y in zip(probabilities+[0.],[0.]+probabilities)]
        weights.append(exp(normalizer)*probabilities[N])
    mass=sum(weights)
    avg=sum(i*w for i,w in enumerate(weights))/mass
    var=sum((i-avg)**2*w for i,w in enumerate(weights))/mass
    print("physical L=%d mean density %.8f variance/L %.8f"%(L,avg/L,var/L))
    return abs(avg/L-(a-1)/a)

P,a=thermo(.5)
finite(8,2,1.31,P)
errors=[physical_volume(L,.5,P,a) for L in (24,48,96,192)]
assert errors[-1]<errors[0]/4
err=[moving(.5,P,a,n) for n in (10,20,40)]
assert err[2]<err[1]<err[0]
for T in (.1,.025,.00625):
    thermo(T)
