"""Verify a two-parameter identity in Z[u,v] and produce a rational instance."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import json

root=Path(__file__).parent
rows=[[col.split() for col in line.split(' | ')] for line in (root/'terms.txt').read_text().splitlines()]
assert len(rows)==19 and all([len(v) for v in row]==[1,9,9,9] for row in rows)
def decode(token):
    if token=='.':return None
    sign=-1 if token.startswith('-') else 1
    a,_,b=token.lstrip('-').partition('/')
    assert set(a)<=set('uvabcfg1') and set(b)<=set('uvabc')
    # g=(2v-u)/v
    return (sign,)+tuple(a.count(c)-b.count(c)-int(c=='v')*a.count('g') for c in 'uvabc')+(a.count('f'),a.count('g'))
terms=[[[decode(z) for z in v] for v in row] for row in rows]
D=(1,1,1,2,1,0,0)
def multiply(A,B):
    R={}
    for (a,b),v in A.items():
        for (c,d),w in B.items():
            t=a+c,b+d
            R[t]=R.get(t,0)+v*w
    return R
def expand(dict_):
    factors=[{(1,0):1},{(0,1):1},{(0,0):1,(1,0):-1},{(0,0):1,(0,1):-1},
             {(0,1):1,(1,0):-1},{(0,0):2,(1,0):-1},{(0,1):2,(1,0):-1}]
    total={}
    for powers,value in dict_.items():
        p={(0,0):value}
        assert min(powers)>=0
        for factor,k in zip(factors,powers):
            for _ in range(k):p=multiply(p,factor)
        for m,a in p.items():total[m]=total.get(m,0)+a
    return {k:a for k,a in total.items() if a}

def prove():
    # Coefficient of X_ij Y_kl in result(m,n).
    def pos(i,j):return 3*i+j
    count=0
    for i,j,k,l,m,n in product(range(3),repeat=6):
        val=int(j==k and i==m and l==n)-int(l==i and k==m and j==n)
        total={D:-val}
        for W,A,B,C in terms:
            a,b,c,w=A[pos(j,i)],B[pos(l,k)],C[pos(m,n)],W[0]
            if not all([a,b,c,w]):continue
            q=tuple(sum(t) for t in zip(a[1:],b[1:],c[1:],w[1:],D))
            total[q]=total.get(q,0)+a[0]*b[0]*c[0]*w[0]
        assert not expand(total),(i,j,k,l,m,n)
        count+=1
    print('polynomial identities on the full 3 by 3 commutator',count)

def evalat(u,v):
    def e(t):
        if t is None:return Fraction(0)
        a=Fraction(t[0])
        for f,n in zip((u,v,1-u,1-v,v-u,2-u,2*v-u),t[1:]):a*=f**n
        return a
    def dual(t):return [t[k] for k in [3,6,1,7,2,5]]+[t[0]-t[4],t[4]-t[8]]
    out=[]
    for w,A,B,C in terms:
        a,b,c=([e(z) for z in v0] for v0 in (A,B,C))
        assert sum(c[::4])==0
        d=[c[k] for k in (1,2,3,5,6,7)]+[c[0],-c[8]]
        out.append([list(map(str,v1)) for v1 in (dual(a),dual(b),[e(w[0])*x for x in d])])
    return out

if __name__=='__main__':
    prove()
    out=evalat(Fraction(1,2),Fraction(2,3))
    (root/'submission').mkdir(exist_ok=True)
    (root/'submission/decomp.json').write_text(json.dumps({'sl3':out},indent=1)+'\n')
    print('rational products for sl3',len(out))
