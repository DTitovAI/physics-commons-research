"""Exact free-word checks of the shared expansion. Python standard library."""
from fractions import Fraction as F
from math import factorial

def mul(x,y):
    z={}
    for a,v in x.items():
        for b,w in y.items():
            key=a+b
            z[key]=z.get(key,0)+v*w
    return {a:v for a,v in z.items() if v}

def add(x,y,w=1):
    z=x.copy()
    for a,v in y.items():
        z[a]=z.get(a,0)+w*v
    return {a:v for a,v in z.items() if v}

def power(x,n):
    z={'':F(1)}
    for _ in range(n):
        z=mul(z,x)
    return z

def product(x,y,n):
    z=[{} for _ in range(n+1)]
    for i,xi in enumerate(x):
        for j,yj in enumerate(y[:n+1-i]):
            z[i+j]=add(z[i+j],mul(xi,yj))
    return z

def bracket(x,y):
    return add(mul(x,y),mul(y,x),-1)

def word_brackets(x):
    z={}
    for w,c in x.items():
        v={w[0]:F(1)}
        for letter in w[1:]:
            v=bracket(v,{letter:F(1)})
        z=add(z,v,c/len(w))
    return z

def run(name,stages,n=10):
    one={'':F(1)}
    ident=[one]+[{} for _ in range(n)]
    p=ident
    for stage in stages:
        e=[add({},power(stage,k),F(1,factorial(k))) for k in range(n+1)]
        p=product(p,e,n)
    x=[{}]+p[1:]
    y=ident
    log=[{} for _ in range(n+1)]
    for k in range(1,n+1):
        y=product(y,x,n)
        log=[add(a,b,F((-1)**(k+1),k)) for a,b in zip(log,y)]
    for k in range(1,n+1):
        assert log[k]==word_brackets(log[k])
    if name=='drift-kick':
        d,v=stages
        assert log[2]==add({},bracket(d,v),F(1,2))
        assert log[3]==add({},add(bracket(d,bracket(d,v)),bracket(v,bracket(v,d))),F(1,12))
    else:
        assert all(not log[k] for k in range(2,n+1,2))
    # In the associative algebra, exp(log P) commutes with its logarithm.
    # Delete the last term and test the extra degree of cancellation.
    trunc=log[:n]+[{}]
    assert product(p,trunc,n)==product(trunc,p,n)
    # Independent pullback by nested commutators, keeping the energy degree offset.
    energies=log[1:]
    for stage in stages[::-1]:
        z=[{} for _ in range(n)]
        for i,a in enumerate(energies):
            h=a
            for j in range(n-i):
                z[i+j]=add(z[i+j],h,F(1,factorial(j)))
                h=bracket(stage,h)
        energies=z
    assert energies==log[1:]
    print(name, 'Dynkin and energy identities through order',n,'log word counts',[len(a) for a in log[1:]])

if __name__=='__main__':
    assert __debug__
    run('drift-kick',[{'D':F(1)},{'V':F(1)}])
    # Rational symmetric surrogate for the algebraic reversal test only.
    a={'D':F(1,4),'K':F(-3,8)}
    b={'D':F(1,2),'K':F(-1,4)}
    run('palindrome',[a,b,a])
