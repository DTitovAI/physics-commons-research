"""Exact independent derivatives in log(seed radius, gamma, AdS radius)."""
from fractions import Fraction as F

def det(a,b,c):
    return sum(a[i]*(b[j]*c[k]-b[k]*c[j]) for i,j,k in [(0,1,2),(1,2,0),(2,0,1)])

def check(y,s,show=False):
    g=y*y
    h=g*g
    d=s*y**3  # (rs / rh)^3 at this point
    # M, TS, Omega J, PV in units of omega rh^3/(16 pi L^2)
    M=3*h-1+d
    TS=F(3)
    OJ=3*(h-1)
    PV=(3*h+1-d)/2
    assert M==2*(TS+OJ-PV)
    S=[2,1,0]
    J=[3,2+1/(h-1),-1]
    P=[0,0,-2]
    T=[1,-1,-2]
    V=[3*(3*h+1),6*h,-3*d]
    V=[u/(2*PV) for u in V]
    dm=[3*(3*h-1),6*h,-2*(3*h-1)+d]
    for i in range(3):
        assert dm[i]==TS*S[i]+OJ*J[i]+PV*P[i]
    def deriv(f,x,hold):
        return det(f,hold,J)/det(x,hold,J)
    cp=deriv(S,T,P)
    cv=deriv(S,T,V)
    kt=-deriv(V,P,T)
    ks=-deriv(V,P,S)
    ratio=PV/(2*y**3)
    low=3*y+1/y**3-4
    high=(h-1)**2/(y**3*(h+1))
    assert ratio==1+(low-s)/4
    u=(h-1)/(h+1)
    assert ks*ratio==F(3,8)*(high-s)
    assert cp==2/(1+9*u)
    assert deriv(T,P,S)==1+F(3,2)*u
    assert kt-ks==TS/PV*cp*deriv(T,P,S)**2
    assert cv*kt==cp*ks
    assert (ratio<1 and kt>ks>0 and cp>cv>0)==(low<s<high)
    if show:
        for key,value in zip(['sigma lower','sigma upper','R^3','P kappa_S','P kappa_T','C_P/S','C_V/S'],
                             [low,high,ratio,ks,kt,cp,cv]):
            print(key,'=',value,'(~ %.10f)'%float(value))
    return ratio,ks,kt,cp,cv

y=F(6,5)
s=F(1,5)
r,ks,kt,cp,cv=check(y,s,True)
assert 0<r<1 and 0<ks<kt and 0<cv<cp
assert check(y,F(0))[0]>1
print('Poincare reference R^3 =',check(y,F(0))[0])
count=0
for i in range(1,41):
    for j in range(51):
        check(1+F(i,40), F(j,50))
        count+=1
print('Additional exact checks (including states outside the window):',count)
