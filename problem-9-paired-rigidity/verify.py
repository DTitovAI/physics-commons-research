"""Independent full amplitude calculation using pairs of Gaussian integers, a+b*sqrt(3)."""
from lift import *
def prod(u,v):
    a,b,c,d=u;e,f,g,h=v
    return (a*e-b*f+3*(c*g-d*h),a*f+b*e+3*(c*h+d*g),a*g-b*h+c*e-d*f,a*h+b*g+c*f+d*e)
def add(u,v):return tuple(a+b for a,b in zip(u,v))
one=(1,0,0,0);zero=(0,0,0,0)
def scale(word,w):
    # 2*(a+b*t) times product of physical column prefactors
    a,b=w;z=(2*a+b,0,0,-b)
    for u in word:z=prod(z,[(1,-1,0,0),(0,1,0,0),one][u])
    return z
def power(u,n):
    z=one
    for _ in range(n):z=prod(z,u)
    return z
def verify(X):
    # no support/basis expansion shared with the official verifier
    n=len(next(iter(X)));m=2*n
    # 2*(1-i+i*t) = 2-i+sqrt3
    r=(2,-1,1,0);s=(0,1,1,0) # 2*i*t
    assert prod(s,(1,0,1,0))==prod(r,(1,1,0,0))
    phases=[[0,None,None,1],[0,0,0,2],[0,1,1,0]]
    coeff={w:scale(w,z) for w,z in X.items()}
    mult=[one,(0,1,0,0),(-1,0,0,0),(0,-1,0,0)]
    for k in range(2**m):
        z=zero
        for w,u in coeff.items():
            phase=0
            for p,d in enumerate(w):
                f=phases[d][(k>>(2*p))&3]
                if f is None:break
                phase+=f
            else:z=add(z,prod(u,mult[phase%4]))
        v=power((1,0,1,0),k.bit_count())
        # z = 2*(1-i+i*t)^n w0^popcount, w0=(1+i)/(1+sqrt3)
        assert prod(tuple(a*2**(n-1) for a in z),v)==prod(power(r,n),power((1,1,0,0),k.bit_count()))
    print(m,len(X),'terms;',2**m,'amplitudes verified')
def entry(X):
    check(X);verify(X)
    return {'m':2*len(next(iter(X))),'states':[state(''.join(map(str,k))) for k in sorted(X)]}
def pair():
    X=first()
    Y=lift(X,trans(X,(2,1,1,1,1)))
    assert len(X)==15 and len(Y)==24
    return X,Y
if __name__=='__main__':
    data={'decompositions':[entry(A) for A in pair()]}
    open('submission/decompositions.json','w').write(json.dumps(data,indent=1)+'\n')
