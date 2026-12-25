"""Exact certificate for the log derivative. Python 3, standard library only."""
from fractions import Fraction as R
from math import factorial, prod

def rising(a,k):
    return prod(a+j for j in range(k))

def beta_tail(m,k):
    # Sum from k of j(j+1) E Z^j, Z ~ Beta(m/2,m/2+1).
    a=R(m,2)
    z=rising(a,k)/rising(m+1,k)
    return z*(m+k)/a*(k*(k+1)+2*(k+1)*(a+k)/(a-1)
                       +2*(a+k)*(a+k+1)/((a-1)*(a-2)))

def corner_tail(k):
    a=R(5,2)
    ratio=R(9,10)*(1+a/k)
    assert ratio<1
    bulk=k*R(9,10)**k*rising(a,k)/factorial(k)/(1-ratio)
    z=rising(a,k)/rising(5,k)
    corner=5*R(5,9)**4*z*(4+k)/(a-1)*(k+(a+k)/(a-2))
    return bulk+corner

def large_dimensions():
    m=80
    k=16
    c=[R(1)]
    for i in range(1,k):
        c.append(c[-1]*R(2*i-1,m))
    powers=[R(1)]+[R(0)]*(k-1)
    bound=R(0)
    for j in range(1,k):
        powers=[sum(powers[i-l]*c[l] for l in range(1,i+1)) for i in range(k)]
        bound+=sum(i*powers[i] for i in range(k))*m**j/factorial(j)
    bound+=R(m+1,m)*beta_tail(m,k)
    assert bound<R(31,10)
    assert R(31,27)<R(5,4)-R(6,80)
    print("n >= 80, floor(10^6 times derivative upper bound for D):",int(bound*10**6))

def cutoff(n):
    if n<=4: return 2048
    if n==5: return 1024
    if n<=8: return 512
    return 128

def coefficients():
    # Integer coefficients of (sum_i (2i-1)!! z^i)^m.
    f=[1]+[0]*2047
    for m in range(1,81):
        k=max(129,cutoff(m-1))
        row=[R(1)]
        denom=1
        for i in range(1,k):
            term,rem=divmod((m+2*i-2)*f[i-1],m)
            assert not rem
            f[i]+=term
            denom*=m+2*i-1
            row.append(R(f[i],denom))
        assert row[1]==R(m,m+1)
        assert row[2]==R(m*(m+5),2*(m+1)*(m+3))
        yield m,row

def radial(n):
    row=[R(1)]
    moment=binom=R(1)
    for i in range(1,512):
        moment=(R(n,2**i)+2*i*moment)/(n+2*i)
        binom*=R(2*i-1,2*i)
        row.append(moment*binom)
    return row

# Rounded only outwards. Each bound is an integer in units 10^-24.
S=10**24
def enclose(row):
    return [(int(S*c),-((-S*c)//1)) for c in row]

def evaluate(bounds,x):
    p,q=x.numerator,x.denominator
    lo=hi=dl=dh=0
    for L,H in reversed(bounds):
        if p>=0:
            dl,dh=lo+p*dl//q,hi-((-p*dh)//q)
            lo,hi=L+p*lo//q,H-((-p*hi)//q)
        else:
            dl,dh=lo+p*dh//q,hi-((-p*dl)//q)
            lo,hi=L+p*hi//q,H-((-p*lo)//q)
    assert 0<lo<=hi and 0<dl<=dh
    return R(dl,hi),R(dh,lo),lo

def cover(n,link,den):
    k=cutoff(n)
    tail=corner_tail(k) if n==4 else beta_tail(n+1,k)
    A=enclose(link[:129])
    B=enclose(radial(n))
    D=enclose(den[:k])
    assert len(A)==129 and len(B)==512 and len(D)==k
    def visit(l,r,depth):
        left=evaluate(A,l-1)[0]+evaluate(B,l)[0]
        _,right,low=evaluate(D,r)
        margin=left-right-S*r**(k-1)*tail/low
        if margin>R(1,1000):
            return [(l,r,margin)]
        assert depth<14
        mid=(l+r)/2
        return visit(l,mid,depth+1)+visit(mid,r,depth+1)
    cert=visit(R(0),R(1),0)
    assert cert[0][0]==0 and cert[-1][1]==1
    assert all(a[1]==b[0] for a,b in zip(cert,cert[1:]))
    return cert

def main():
    if not __debug__:
        raise SystemExit("Rerun without optimization")
    large_dimensions()
    count=0
    margins=[]
    for m,den in coefficients():
        if m>=5:
            cert=cover(m-1,last,den)
            count+=len(cert)
            margins.extend(x[2] for x in cert)
            print("n, intervals, minimum certified margin in millionths:",
                  m-1,len(cert),int(10**6*min(x[2] for x in cert)))
        last=den
    print("dimensions 4 to 79, intervals:",count,"global floor in millionths:",int(10**6*min(margins)))

if __name__=="__main__":
    main()
