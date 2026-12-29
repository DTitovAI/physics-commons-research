"""Second implementation of the numerical enclosure with different thresholds and mesh."""
from decimal import Decimal as D,localcontext,ROUND_CEILING,ROUND_FLOOR
def certify(P,V,A,Q,filtered=False):
    # Upward rounding except the subtracted mass square.
    with localcontext() as ctx:
        ctx.prec=44
        ctx.rounding=ROUND_CEILING
        def sq(x):
            return x*x
        def rt(x):
            d=x.sqrt()
            return d.next_plus()
        # Exact e^(-threshold/2) upper enclosure via correctly-rounded Decimal and one ulp.
        ts=[(D(t)/2,(-D(t)/4).exp().next_plus()) for t in range(4,97,3)]
        p,v=D(P),D(V)
        scale=D(A)
        H=p*p+p/3+v/3+2*p*v+v*v
        n=8192
        g,y,h=p*p,D(0),D(0)
        for step in range(n):
            z=D(step+1)/n
            m=p+v*z
            cost=z*H/10 if filtered else D(0)
            with localcontext() as down:
                down.rounding=ROUND_FLOOR
                low=p+v*step/n-cost
                assert low>0
                sub=sq(low)
            # A separate deterministic candidate box from an inflated predictor.
            def f(G,Y):
                r=2*rt(G)
                f0=2*rt(2*G-sub)
                u0=rt(v*z/2)
                u1=rt(2*m/9)
                a,b,c=D(1),D(1),r
                for t,e in ts:
                    x=rt(t*Y)
                    a=min(a,t*Y+r*e)
                    b=min(b,sq(x+u0)+r*e)
                    c=min(c,sq(x+u1)+r*e)
                assert max(a,b)<1
                return (2*v*m+f0*rt(m*c/5))/n,f0*rt(m*a)/n,(v+f0*rt(p*b))/n
            dg,dy,_=f(g,y)
            for inflate in (D("1.02"),D(2),D(10),D(100),D(2000)):
                G=g+inflate*dg
                Y=y+inflate*dy+D("1e-10")
                x1,x2,x3=f(G,Y)
                if g+x1<G and y+x2<Y:
                    break
            else: raise ArithmeticError(step)
            g+=x1
            y+=x2
            h+=x3
        # p,v,scale are short exact decimals. Use an exact rational final comparison.
        from fractions import Fraction as F
        P,V,J,A=map(F,(p,v,h,scale))
        err=P-A*(2*P+V-J)+A*A*(P+2*V)
        adjustment=F(1)
        if filtered:
            assert F(H)>=P**2+(P+V)/3+2*P*V+V**2>J
            extra=(1-A)*max(F(0),A*F(H)-P*F(97,300))/10
            assert extra>0
            err+=extra
            adjustment=F((D(1)/30).exp().next_plus())
        print('positive filtering' if filtered else 'zero filtering')
        assert err>0 and F(Q).denominator==100
        assert (P/(err*adjustment))**100>2**F(Q).numerator
        print("pass",P,V,"j upper",h,"distortion upper",D(err.numerator)/D(err.denominator),"rate >",Q)
if __name__=="__main__":
    assert __debug__
    certify(".036",".001",".930","3.53")
    certify(".016",".0001",".984","5.63")
    certify(".036",".001",".930","3.47",True)
    certify(".016",".0001",".984","5.57",True)
