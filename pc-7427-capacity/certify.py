"""Upper enclosures of every differential inequality. No floating-point decisions."""
from fractions import Fraction as F
from math import isqrt, factorial
from functools import lru_cache
S=10**24
def ceil_div(x,y):
    return -((-x)//y)
def up(x):
    return ceil_div(x.numerator*S,x.denominator)
def down(x):
    return x.numerator*S//x.denominator
def mul(x,y):
    assert x>=0 and y>=0
    return ceil_div(x*y,S)
def root(x):
    assert x>=0
    return isqrt(x*S)+1
def show(x):
    return f"{x//S}.{x%S:024d}"
def exp_lo(x):
    return sum(x**i/factorial(i) for i in range(96))
# x is always Fraction. Bound e^(-t/2) by the reciprocal of a positive Taylor sum.
thresholds=tuple((t,up(1/exp_lo(F(t,2)))) for t in range(1,55))
def compare(p,v,N,scale,goal,filtered=False):
    # Both test cases have detector variance v.
    assert (p*S).denominator==(v*S).denominator==1
    pp,vv=up(p),up(v)
    g,y,j=up(p*p),0,0
    H=p*p+p/3+v/3+2*p*v+v*v
    max_steps=0
    for i in range(N):
        right=F(i+1,N)
        M=up(p+v*right)
        m=down(p+v*F(i,N)-(right*H/10 if filtered else 0))
        assert m>0
        m2=m*m//S
        base=(g,y,j)
        # A strict vector supersolution at the end also upper-bounds the whole slab.
        old_g,old_y=g,y
        for attempt in range(80):
            d=root(2*old_g-m2)
            r=root(4*old_g)
            u=root(up(v*right/2))
            w=root(ceil_div(2*M,9))
            A=B=C=10**5*S
            for t,e in thresholds:
                tail=mul(e,r)
                z=root(t*old_y)
                A=min(A,t*old_y+tail)
                B=min(B,mul(z+u,z+u)+tail)
                C=min(C,mul(z+w,z+w)+tail)
            assert max(A,B,C) < 10**5*S
            C=min(C,r)
            a=root(mul(M,A))
            b=root(mul(pp,B))
            c=root(ceil_div(mul(M,C),5))
            rates=(2*(mul(vv,M)+mul(d,c)),2*mul(d,a),vv+2*mul(d,b))
            ng,ny,nj=(x+ceil_div(f,N) for x,f in zip(base,rates))
            if ng<old_g and ny<old_y:
                g,y,j=ng,ny,nj
                max_steps=max(max_steps,attempt+1)
                break
            # Rounding cushion only enlarges the box. Re-evaluate rates on the enlarged box.
            old_g=max(old_g,ng+10**7)
            old_y=max(old_y,ny+10**7)
        else:
            raise ArithmeticError(i)
    J=F(j,S)
    err=scale*J+(1-scale)*(p-scale*(p+v))+scale**2*v
    assert 0<scale<=1 and 0<err<p
    fac=F(1)
    if filtered:
        err+=(1-scale)*max(0,scale*H-p/3+p/100)/10
        fac=sum(F(-1,30)**k/factorial(k) for k in range(10))
    assert (p*fac/err)**goal.denominator>2**goal.numerator
    print('positive filtering' if filtered else 'zero filtering')
    print('p',p,'v=sigma^2',v,'slabs',N,'max box attempts',max_steps)
    print('g <=',show(g),'y <=',show(y),'j <=',show(j))
    print('scale',scale,'distortion <=',show(up(err)),'strict lower in bits',goal)
    return err
if __name__=="__main__":
    assert __debug__
    compare(F(36,1000),F(1,1000),4096,F(93,100),F(353,100))
    compare(F(16,1000),F(1,10000),4096,F(984,1000),F(563,100))
    compare(F(36,1000),F(1,1000),4096,F(93,100),F(347,100),True)
    compare(F(16,1000),F(1,10000),4096,F(984,1000),F(557,100),True)
