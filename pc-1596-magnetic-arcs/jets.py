"""Weighted resonances of the two magnetic branches, exact finite-field reduction."""
from math import gcd

P = 232792561
G = 71
R2 = 5750
ROOT = [213003943,108409151,181318458,12598947,182195567,167419741,111111513,
        222283723,79314866,70616679,141830160,173532090,197755727,1806780]
if not __debug__:
    raise RuntimeError('Enable assertions.')
def inv(x):
    return pow(x,-1,P)

# A monomial is a tuple of indices. Its weight is the sum of those indices.
def add(*terms):
    out={}
    for a in terms:
        for m,x in a.items():
            out[m]=(out.get(m,0)+x)%P
    return {m:x for m,x in out.items() if x}

def scale(a,x):
    return {m:t*x%P for m,t in a.items() if t*x%P}

def mul(a,b,n):
    out={}
    for s,x in a.items():
        d=n-sum(s)
        for t,y in b.items():
            if sum(t)<=d:
                k=tuple(sorted(s+t))
                out[k]=(out.get(k,0)+x*y)%P
    return out

def shift(a,z):
    return {m:t*pow(z,sum(m),P)%P for m,t in a.items()}

def part(a,k):
    return {m:t for m,t in a.items() if sum(m)==k and t}

def branch(q,z,k0,radial):
    zi=inv(z)
    u=(2-z-zi)%P
    assert (k0*k0-1+4*R2*inv(u))%P==0
    hess=(-k0*(z+zi)+2*R2*inv(k0*u*u)*(z-zi)**2+z-zi)%P
    lin=2*q*(k0*u+z-zi)%P
    assert lin*hess%P
    one={():1}

    def residual(h,n):
        # Evaluation at one vertex using x=1+h as the angular multiplier.
        x=add(one,h)
        y=one
        for _ in range(n//2):
            y=add(one,scale(mul(h,y,n),-1))
        val=one
        der={}
        power=x
        for j in range(2,min(q-1,n)+1):
            power=mul(power,x,n-2)
            a=mul(radial[j],power,n)
            val=add(val,a)
            der=add(der,scale(a,j))
        X,Y=mul(val,x,n),mul(val,y,n)
        dX=mul(add(der,val),x,n)
        dY=mul(add(der,scale(val,-1)),y,n)
        result={}
        for sign,t in [(1,z),(-1,zi)]:
            B=scale(shift(X,t),t)
            D=scale(shift(Y,t),inv(t))
            dx=add(X,scale(B,-1))
            dy=add(Y,scale(D,-1))
            U=mul(dx,dy,n)
            assert U[()]==u
            # K^2 U = U-4 r^2. Formal Newton iteration with the constant inverse.
            dU=add(mul(dX,dy,n),mul(dY,dx,n))
            dA=add(mul(dY,B,n),scale(mul(dX,D,n),-1))
            K={():k0}
            for _ in range(n//2):
                eq=add(mul(add(mul(K,K,n),scale(one,-1)),U,n),{():4*R2})
                K=add(K,scale(eq,-inv(2*k0*u)))
            result=add(result,mul(K,dU,n),scale(dA,sign))
        return result

    h={}
    for n in range(2,q-1):
        g=part(residual(h,n),n)
        eig=hess*(2-pow(z,n,P)-pow(zi,n,P))%P
        h=add(h,scale(g,-inv(eig)))
    v=residual(h,q)
    assert all(sum(m)>=q-1 for m in v)
    return scale(part(v,q),-inv(lin))

def equations(Q,top):
    assert 7<=Q<=top<=20
    assert P>2 and all(P%d for d in range(2,1+int(P**.5)))
    radial={m:{(m,):1} for m in range(2,Q)}
    for q in range(Q,top+1):
        z=pow(G,(P-1)//q,P)
        assert pow(z,q,P)==1 and all(pow(z,k,P)!=1 for k in range(1,q))
        x=branch(q,z,ROOT[q-7],radial)
        y=branch(q,z,-ROOT[q-7]%P,radial)
        radial[q]=scale(add(x,y),inv(2))
        f=add(x,scale(y,-1))
        assert f and all(sum(m)==q for m in f)
        yield f

if __name__=='__main__':
    for q,f in enumerate(equations(7,12),7):
        print(q,sorted(f.items()))
