"""Check the five-point contraction and the SLP exactly in the invariant variables."""
from itertools import combinations, permutations
from math import prod
from pathlib import Path
from sympy import symbols,Matrix,cancel,expand,Rational
def expand_word(w):
    words={(0,):1}
    for a in w:
        words={p:v for q,t in words.items() for p,v in ((q+(a,),t),((a,)+q,-t))}
    return {p+(4,):v for p,v in words.items()}
def gram(r,s):
    def loops(x,y):
        a=dict(zip(x,x[1:]+x[:1]))
        b=dict(zip(y[1:]+y[:1],y))
        unseen=set(x)
        m=0
        while unseen:
            i=next(iter(unseen));m+=1
            while i in unseen:
                unseen.remove(i)
                i=a[b[i]]
        return 3**m
    return sum(v*w*loops(p,q) for p,v in r.items() for q,w in s.items())
if not __debug__:raise SystemExit("enable assertions")
words=list(permutations([1,2,3]))
cyc=[(0,)+t for t in permutations([1,2,3,4]) if t[0]<t[-1]]
K=[]
for t in cyc:
    cut=t.index(4)
    left,right=t[1:cut],t[:cut:-1]
    K.append([(-1)**len(right) if tuple(i for i in w if i in left)==left and
              tuple(i for i in w if i in right)==right else 0 for w in words])
ex=list(map(expand_word,words))
assert Matrix([[gram(v,w) for w in ex] for v in ex])==432*Matrix(K).T*Matrix(K)
a,b,c,d,e=symbols("a b c d e")
s={(0,1):a,(2,3):b,(0,2):c,(1,3):d,(0,3):e,(1,2):-a-b-c-d-e}
for i in range(4):
    s[i,4]=-sum(v for k,v in s.items() if i in k)
P=sum(prod(s[tuple(sorted(q))] for q in zip(t,t[1:]+t[:1])) for t in cyc)
Q=sum(q**4 for q in s.values())
T=prod(s.values())
lines=(Path(__file__).parent/'submission'/'n5.slp').read_text().splitlines()
assert len(lines)==93
vals={'2':Rational(2),'3':Rational(3),'4':Rational(4),'432':Rational(432)}
for i,((u,v),var) in enumerate(zip(s, (a,b,c,d,e))):
    k=7*i
    block=lines[k:k+7]
    for j in range(4):
        assert block[j]==f'm{k+j} = mul p{u+1}_{j} p{v+1}_{j}'
    for j in range(3):
        assert block[4+j]==f'm{k+4+j} = sub m{k+3+j if j else k} m{k+1+j}'
    vals[f'm{k+6}']=var
for line in lines[35:-1]:
    v,eq,op,i,j=line.split()
    x,y=vals[i],vals[j]
    vals[v]={'add':lambda:x+y,'sub':lambda:x-y,'mul':lambda:x*y,'div':lambda:x/y}[op]()
assert cancel(vals[lines[-1].split()[1]]-432*Q*P/T)==0
print("five-point shuffle, colour matrix and 92-operation program verified")
