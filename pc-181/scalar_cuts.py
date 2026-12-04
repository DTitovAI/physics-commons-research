"""Independent exact check using color-ordered Berends-Giele tree currents.

The scalar product uses Q(a,b,c,x,y,u,v,h) with independent polarization
symbols. No projection onto a polarization pair is made.
"""
from functools import lru_cache
from itertools import permutations
import json
from sympy.polys.fields import field
from sympy import QQ

fieldQ,a,b,c,x,y,u1,u2,u3,v12,v13,v21,v23,v31,v32,h12,h13,h23=field(
    'a,b,c,x,y,u1,u2,u3,v12,v13,v21,v23,v31,v32,h12,h13,h23',QQ)
z=fieldQ.zero
one=fieldQ.one
P=tuple(one if i==0 else z for i in range(7))
k=[tuple(one if j==i else z for j in range(7)) for i in range(1,4)]
e=[tuple(one if j==i else z for j in range(7)) for i in range(4,7)]
G=[[z for _ in range(7)] for _ in range(7)]
for i,j,w in [(0,1,x),(0,2,y-x-a),(0,3,-y-b-c),(1,2,a),(2,3,b),(1,3,c),
              (0,4,u1),(0,5,u2),(0,6,u3),(2,4,v12),(3,4,v13),(1,5,v21),
              (3,5,v23),(1,6,v31),(2,6,v32),(4,5,2*h12),(4,6,2*h13),(5,6,2*h23)]:
    G[i][j]=G[j][i]=w/2


def add(*pairs):
    return tuple(sum((s*v[i] for s,v in pairs),z) for i in range(7))


def dot(v,w):
    return sum((s*t*G[i][j] for i,s in enumerate(v) if s
                for j,t in enumerate(w) if t and G[i][j]),z)


@lru_cache(None)
def K(word):
    return add(*((one,k[t]) for t in word))


@lru_cache(None)
def J(word):
    if len(word)==1:return e[word[0]]
    terms=[]
    for n in range(1,len(word)):
        l,r=word[:n],word[n:]
        A,B=J(l),J(r)
        terms.extend([(dot(A,B),add((1,K(l)),(-1,K(r)))),
                      (2*dot(A,K(r)),B),(-2*dot(B,K(l)),A)])
    if len(word)==3:
        A,B,C=(e[t] for t in word)
        terms.extend([(2*dot(A,C),B),(-dot(A,B),C),(-dot(B,C),A)])
    return tuple(v/dot(K(word),K(word)) for v in add(*terms))


def scalar_corner(word):
    beta=[one]
    for m in range(1,len(word)+1):
        out=z
        for j in range(m):
            Q=add((2,P),(2,K(word[:j])),(1,K(word[j:m])))
            out-=beta[j]*dot(Q,J(word[j:m]))
            for r in range(j+1,m):
                out-=beta[j]*dot(J(word[j:r]),J(word[r:m]))
        if m<len(word):
            p=add((1,P),(1,K(word[:m])))
            out/=dot(p,p)
        beta.append(out)
    return beta[-1]


def cut3(N):
    n,m,v,r,h,t=(N[o] for o in [(0,1,2),(1,0,2),(0,2,1),(2,0,1),(1,2,0),(2,1,0)])
    S=a+b+c
    return n/(x*y)+(n-m)/(a*y)+(n-v)/(b*x)+(n-m-r+t)/(a*S)+(n-v-h+t)/(b*S)


def seed(word,pole):
    i,j,k0=word
    if pole=='c':
        return -2*dot(e[i],e[j])*dot(e[k0],k[i])/dot(k[i],k[k0])
    X=2*dot(e[k0],add((1,k[j]),(-1,k[i])))
    Y=2*dot(e[j],k[i])
    return 2*(dot(e[i],e[j])*X+dot(e[i],e[k0])*Y)/(a+b+c)


def three(pole):
    N={}
    for word in permutations(range(3)):
        i,j,k0=word
        q1=add((1,P),(1,k[i]))
        q2=add((1,q1),(1,k[j]))
        r1,r2=dot(q1,q1),dot(q2,q2)
        al0,al1,al2=2*dot(e[i],P),2*dot(e[j],q1),2*dot(e[k0],q2)
        N[word]=(al0*al1*al2-r1*dot(e[i],e[j])*al2-r2*dot(e[j],e[k0])*al0
                 +r1*r2*(seed(word,pole)-seed(word[::-1],pole))/2)
    return cut3(N)+scalar_corner((0,1,2))


def double():
    n={}
    for i,j in ((0,1),(1,0)):
        q=add((1,P),(1,k[i]))
        n[i,j]=4*dot(P,e[i])*dot(q,e[j])-dot(q,q)*dot(e[i],e[j])
    d=n[0,1]/x+(n[0,1]-n[1,0])/a-scalar_corner((0,1))
    # The outgoing two-leg current is on shell precisely at y=0.
    return d.numer.evaluate([(fieldQ.ring.gens[4],QQ(0))]) if d else 0


if __name__=='__main__':
    result={'triple_c_full_polarization_zero':not three('c'),
            'triple_S_full_polarization_zero':not three('S'),
            'two_leg_corner_difference_zero_on_shell':not double()}
    print(json.dumps(result))
    assert all(result.values())
