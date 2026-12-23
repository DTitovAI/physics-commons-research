"""Rational polynomial diagnostics for the shell response."""
from fractions import Fraction as Q
from math import comb


def add(out, v, a):
    for j, x in v.items():
        out[j] = out.get(j,0) + a*x


def times_t(d, v):
    out = {}
    for j,x in v.items():
        c = Q(j, 2*j+d-1)
        if j:
            out[j-1] = out.get(j-1,0)+c*x
        out[j+1] = out.get(j+1,0)+(1-c)*x
    return out


def products(d, m, last):
    # P_m P_k expanded by increasing k in the normalized zonal basis
    row = [{m:Q(1)} if m>=0 else {}]
    for k in range(last):
        c = Q(k,2*k+d-1)
        z = times_t(d,row[k])
        if k:
            add(z,row[k-1],-c)
        row.append({j:x/(1-c) for j,x in z.items() if x})
    return row


def run(d,m):
    last = 2*m+d+7
    G = products(d,m,last)
    H = products(d,m-1,last)
    M = (2*m+d-2)*(2*m+d)
    beta = Q(d-2,M)
    I = []
    for k,row in enumerate(G):
        assert sum(row.values())==1 and min(row.values())>0
        assert set(row)==set(range(abs(k-m),k+m+1,2))
        I.append(sum((x/((i-m)*(i+m+d-1)) for i,x in row.items() if i!=m),Q(0)))
    assert I[1]==beta
    assert set(G[m])==set(range(0,2*m+1,2))
    for k in range(last):
        A = Q((k+1)*(k+d-1)*(2*m+d-2-k)*(2*m+d+k),2*k+d-1)
        B = Q(k*(k+d-2)*(k-2*m-1)*(k+2*m+2*d-3),2*k+d-1)
        assert A+B==M+(d-4)*k*(k+d-1)
        # Direct evaluation of the resonant coefficient from u, before integration by parts
        correction = ((k+2-d-2*m)*times_t(d,G[k]).get(m,0)
                      - k*G[k-1].get(m,0)+2*m*H[k].get(m,0))
        assert A*I[k+1]+B*I[k-1]==d-2+correction
        if k%2==0 or k>2*m+1:
            assert correction==0
        if k==2*m+1:
            assert correction<0
        if d>=5 and 2*m+1<=k<2*m+d-2:
            assert A>M
    if d>=5:
        assert all(x<beta for j,x in enumerate(I) if j>1 and (j%2 or j>2*m))
    if d==4 and m>=1:
        assert I[3]==beta
    if d==3 and m>=1:
        assert I[3]>beta
    assert sum(comb(j+d,d)-comb(j+d-2,d) for j in range(m+1)) == (
        Q(2*m+d,d)*comb(m+d-1,m))
    return last


if __name__=='__main__':
    assert __debug__
    cases = [(d,m) for d in range(3,16) for m in range(9)]
    print('Exact recurrence identities including the resonant coefficients:',sum(run(*x) for x in cases))
    print('Strict gap for sampled allowed degrees: 99 pairs, d=5..15 and m=0..8')
    print('Degree three at m=1..8: neutral for d=4 and above threshold for d=3')


def partner(n,y,s):
    # y=tanh(t), sech(t)^2=1-y^2. Integrate (1-y^2)^(n-1) exactly.
    F = 1+s*sum((-1)**j*comb(n-1,j)*(y**(2*j+1)+1)/(2*j+1) for j in range(n))
    g = s*(1-y*y)**n/F
    b0 = -n*y
    b = b0-g
    bp = -n*(1-y*y) - (2*b0*g-g*g)
    assert b*b-bp == b0*b0+n*(1-y*y)
    q = b*b+bp-n*n
    assert q<0 and q == -n*(n+1)*(1-y*y)-2*(2*b0*g-g*g)
    return q


if __name__=='__main__':
    for n in range(2,10):
        for j in range(-9,10):
            for s in (Q(-1,20),Q(1,20)):
                partner(n,Q(j,10),s)
    print('Dimension-four common partner and potential identity: 304 rational tests')
    print('Dimension-six quotient tie at m=1:', Q(8*6**3,12**3)==1)
    print('finite checks passed')
