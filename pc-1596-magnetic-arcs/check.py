"""Macaulay matrices at one good reduction, plus independent action checks."""
from functools import lru_cache
from math import prod
import random
from flint import nmod_mat
import jets as J
from jets import P,G,R2,ROOT,inv
Q=10
TOP=20
@lru_cache(None)
def monomials(w,a=2):
    if w==0:
        return [()]
    return [(i,)+t for i in range(a,min(Q,w+1)) for t in monomials(w-i,i)]

def matrix(fs,w):
    cols={s:i for i,s in enumerate(monomials(w))}
    rows=[(q,f,t) for q,f in enumerate(fs,Q) for t in monomials(w-q)]
    M=nmod_mat(len(rows),len(cols),P)
    for i,(q,f,t) in enumerate(rows):
        for m,x in f.items():
            M[i,cols[tuple(sorted(t+m))]]=x
    r=M.rank()
    print('weight, rows, columns, rank',w,len(rows),len(cols),r,flush=True)
    assert r==len(cols)
    return {i for i in range(2,Q) if w%i==0}

def evaluate(f,a):
    return sum(t*prod(a[m] for m in s) for s,t in f.items())%P

# Arithmetic in one parameter. Use v = log(x), not x-1.
def scalar(q,z,b,rad):
    def plus(*terms):
        return [sum(t)%P for t in zip(*terms)]
    def mult(*factors):
        L=one
        for g in factors:
            if type(g)==int:
                L=[v*g%P for v in L]
            else:
                L=[sum(L[i]*g[k-i] for i in range(k+1))%P for k in range(q+1)]
        return L
    def turn(x,p):
        return [v*pow(z,k*p,P)%P for k,v in enumerate(x)]
    def ex(x):
        y=[1]
        for k in range(1,q+1):
            y.append(sum(i*x[i]*y[k-i] for i in range(1,k+1))*inv(k)%P)
        return y
    one=[1]+[0]*q
    v=[0]*(q+1)
    def edge():
        r=one
        dr=mult(0,one)
        for k in range(2,q):
            term=mult(rad[k],[0]*k+ex(mult(k,v))[:q+1-k])
            r=plus(r,term)
            dr=plus(dr,mult(k,term))
        s,ds=turn(r,1),turn(dr,1)
        d=plus(turn(v,1),mult(-1,v))
        t=mult(z,ex(d))
        ti=mult(inv(z),ex(mult(-1,d)))
        c=plus(t,ti)
        a=plus(t,mult(-1,ti))
        U=plus(mult(r,r),mult(s,s),mult(-1,r,s,c))
        A=mult(r,s,a)
        K=[b]+[0]*q
        for j in range(1,q+1):
            K[j]=(U[j]-mult(U,K,K)[j])*inv(2*U[0]*b)%P
        h=plus(mult(K,plus(mult(2,r,dr),mult(-1,dr,s,c),A)),
               mult(dr,s,a),mult(-1,r,s,c))
        g=plus(mult(K,plus(mult(2,s,ds),mult(-1,r,ds,c),mult(-1,A))),
               mult(r,ds,a),mult(r,s,c))
        derivative=sum(K[q-j]*j*U[j] for j in range(1,q+1))+q*A[q]
        return plus(h,turn(g,-1)),derivative%P
    # Measure each response by adding a unit at the corresponding order.
    for k in range(2,q):
        old=edge()[0][k]
        v[k]=1
        new=edge()[0][k]
        v[k]=-old*inv(new-old)%P
    g,w=edge()
    assert not any(g[:q]) and g[q]==w
    return -w*inv(2*q*(b*(2-z-inv(z))+z-inv(z)))%P

def test():
    fs=list(J.equations(Q,TOP))
    assert set.union(*(matrix(fs,w) for w in (36,40,42)))==set(range(2,Q))
    rng=random.Random(1596)
    for trial in range(2):
        rad={j:rng.randrange(1,P) for j in range(2,Q)}
        for q,f in enumerate(fs,Q):
            z=pow(G,(P-1)//q,P)
            a,b=(scalar(q,z,k,rad) for k in [ROOT[q-7],P-ROOT[q-7]])
            assert evaluate(f,rad)==(a-b)%P
            rad[q]=(a+b)*inv(2)%P
    print('independent scalar logarithmic-coordinate and action tests',4*len(fs))
    # For q=2m the coefficient of c_m^2 in the difference of prescriptions.
    for m in range(5,10):
        q=2*m
        z=pow(G,(P-1)//q,P)
        s2=(2-z-inv(z))*inv(4)%P
        # K = i D/s, z-z^-1 = 4 i s c. Thus D c = -K (z-z^-1)/4.
        expected=ROOT[q-7]*(z-inv(z))*(1-m*m*s2)*inv(4*s2*(1-R2))%P
        got=fs[q-Q][(m,m)]
        assert expected==got!=0,(m,expected,got)
    print('alternating-mode identities',5)

if __name__=='__main__':
    test()
