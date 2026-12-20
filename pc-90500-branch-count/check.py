"""Integer bounds and a direct small stabilizer enumeration, standard library only."""
from itertools import product
from functools import lru_cache
from fractions import Fraction as Q
from math import sqrt

F=(2+sqrt(2))/4
def constants():
    u=Q(853554,10**6)
    assert (4*u-2)**2>2 and u>Q(1,2)
    # f > (47a-1)/45 = 257/1125, hence (a-f)/(1-2f)<1/47
    assert u**1125*2**257<1
    # Raise the bracket in (2) plus 1/500, in base 2, to 47*500.
    assert (u**47*47**47*Q(1,46**46)*2*Q(5,8)**46)**500*2**(47*361)<1
    assert 1/(3-2*Q(6,25))==Q(25,63)
    print("Both strict entropy comparisons certified using rational powers.")
    print("Coefficient 25/63. Counting margin greater than 1/500 bit per input.")

# 0=I, 1=X, 2=Y, 3=Z, signed elements represented by (word, sign)
@lru_cache(None)
def mul(a,b):
    out=tuple(x^y for x,y in zip(a,b))
    k=sum(1 if (x,y) in ((1,2),(2,3),(3,1)) else -1
          for x,y in zip(a,b) if x and y and x!=y)
    return out,(0 if k%2 else (-1 if k%4 else 1))

def audit(n):
    words=list(product(range(4),repeat=n))
    root=((words[0],1),)
    layers=[{root}]
    children={}
    for depth in range(n):
        nxt=set()
        for g in layers[-1]:
            present={a for a,sign in g}
            branches=set()
            for w in words:
                if w in present or any(not mul(w,a)[1] for a in present):
                    continue
                pair=[]
                for outcome in (-1,1):
                    add=[(mul(a,w)[0],mul(a,w)[1]*v*outcome) for a,v in g]
                    child=tuple(sorted(g+tuple(add)))
                    pair.append(child)
                    nxt.add(child)
                branches.add(tuple(sorted(pair)))
            children[g]=branches
        layers.append(nxt)
    assert len(layers[-1])==[0,6,60,1080][n]
    final={}
    for g in layers[-1]:
        J=set()
        while True:
            K=[(w,v) for w,v in g if all(not w[r] for r in J)]
            i=next((r for r in range(n) if len({w[r] for w,v in K})==4),None)
            if i is None:break
            J.add(i)
        j=len(J)
        assert len(K)==1<<(n-2*j)
        axes=[next(iter({w[r] for w,v in K if w[r]}),1) for r in range(n)]
        assert all(not w[r] or w[r]==axes[r] for w,v in K for r in range(n))
        # Compatible assignments as bit sets over full local sign tables
        def signed(w,bits):
            return (-1)**sum(bits[r] for r in range(n) if w[r])
        C=[x for x in product((0,1),repeat=n) if not any(x[r] for r in J)
           and all(signed(w,x)==v for w,v in K)]
        assert len(C)==2**j
        final[g]=(tuple(sorted(J)),K)
        # D times the leaf probability is A+B sqrt(2), computed without rounding.
        A=B=0
        for w,v in g:
            if 3 in w:continue
            k=w.count(0)
            if k%2:B+=v*2**(k//2)
            else:A+=v*2**(k//2)
        for sgn in (1,-1):
            p=(A+sgn*B*sqrt(2))/(sgn*sqrt(2))**(3*n)
            direct=sum(v*(sgn/sqrt(2))**(n-w.count(0)) for w,v in g if 3 not in w)/2**n
            assert p>=-1e-12 and abs(direct-p)<1e-12
            if p>1e-9:assert abs(A*A-2*B*B)>=1
            vals=[]
            for x in C:
                z=1.
                for r in range(n):
                    if r not in J:
                        z*=.5 if axes[r]==3 else (1+sgn*(-1)**x[r]/sqrt(2))/2
                vals.append(z)
            assert p<=sum(vals)/2**j+1e-12
            assert p**3<=sum(v**3 for v in vals)/2**j+1e-12
            assert p<=F**(n-2*j)/2**j+1e-12
    # Adversarial dynamic program. Use every possible independent query at
    # every prefix and let the two child subtrees optimize separately.
    for J in sorted({v[0] for v in final.values()}):
        free=[r for r in range(n) if r not in J]
        m=8**len(free)
        full=(1<<m)-1
        mask={}
        for w in words:
            if any(w[r] for r in J):continue
            bits=[3*k+w[r]-1 for k,r in enumerate(free) if w[r]]
            b=sum(1<<i for i in range(m) if sum((i>>k)&1 for k in bits)%2)
            mask[w,1]=full^b
            mask[w,-1]=b
        tab={}
        for g,(group,K) in final.items():
            b=full if group==J else 0
            if b:
                for w,v in K:b &= mask[w,v]
            tab[g]=[int(z) for z in format(b,'0%db'%m)]
        for layer in reversed(layers[:-1]):
            for g in layer:
                arr=[0]*m
                for u,v in children[g]:
                    arr=[max(x,y+z) for x,y,z in zip(arr,tab[u],tab[v])]
                tab[g]=arr
        assert max(tab[root])<=4**len(J)
        if n==3 and len(J)==1:assert max(tab[root])>1
    print(n,"qubits,",len(final),"signed stabilizer leaves. Both inputs and adaptive count passed.")
if __name__=='__main__':
    constants()
    for t in (1,2,3):audit(t)
