"""Exact local data of the two-register ring. No dependencies."""
from itertools import product
markers=['S','E']
heads='F G C R U V a b k0 k1 h0 h1 r m f g'.split()
D=['D'+i+j for i in '01' for j in '01']
P=['P0','P1']
J=['J0','J1']
extra='A B A1 B1 Z0 Z1 I L M'.split()
alphabet=markers+heads+D+P+J+extra
one={'D10','D11','P1','J1','B','B1','Z1','I','M'}
after={}
def add(left,right):
    for x in left.split():
        assert x not in after
        after[x]=set(right.split())
add('S','D00 D01 D10 D11 F G P0 P1 C R U V A B a k0 h0 I L r m f')
add('E','')
add('D00 D01 D10 D11','D00 D01 D10 D11 F G E')
add('F G C R','D00 D01 D10 D11 E')
add('P0 P1','P0 P1 C R U V')
add('U V a b f g Z1 J0 J1','J0 J1 E')
add('A','A B a k0 h0 E')
add('B','B b k1 h1 E')
add('k0','A B E')
add('k1','B E')
add('h0 r M A1','A1 B1 Z0 E')
add('h1 B1','B1 Z0 E')
add('Z0','Z1')
add('I','I L r m f')
add('L','L r m g')
add('m','M')
assert set(after)==set(alphabet)==set.union(*after.values())|{'S'}
# Replacement, reverse supplied by adjoint, last field = power of z.
rules=[]
def rule(a,b,c=0):
    rules.append((tuple(a.split()),tuple(b.split()),c))
for i,j in product('01',repeat=2):
    d='D'+i+j
    rule('F '+d,d+' F',int(j))
    rule(d+' G','G '+d)
for i in '01':
    rule('C D'+i+'1','P'+i+' C',int(i))
    rule('C D'+i+'0','R D'+i+'1')
    rule('P'+i+' R','R D'+i+'0')
    rule('P'+i+' U','U J'+i)
    rule('V J'+i,'P'+i+' V')
rule('F E','G E')
rule('S G','S C')
rule('S R','S F')
rule('C E','U E')
rule('S U','S a')
rule('S f','S V')
rule('V E','R E')
rule('a J0','A a')
rule('a J1','B b')
rule('b J1','B b')
for i in '01':
    rule('B b J0','h'+i+' Z0 Z1')
    rule('k'+i+' E','h'+i+' E')
    rule('B h1','h'+i+' B1')
for c in 'ab':
    rule(c+' E S','E S k0')
rule('k0 A','A k0')
rule('k0 B','B k1')
rule('k1 B','B k1')
rule('A h0','h0 A1')
rule('S h0','S r')
rule('r A1','L r')
rule('r B1','m M')
rule('L m M','m M A1')
for c in 'SI':
    rule(c+' m M',c+' I r')
rule('r Z0 Z1','L g J1')
rule('r E','f E')
rule('r E','g E')
rule('L g','f J0')
rule('L g','g J0')
rule('I f','f J1')
def bad(a,b):
    return int(b not in after[a])
def defects(x):
    return sum(bad(a,b) for a,b in zip(x,x[1:]))
def charge(x):
    return (x.count('S'),x.count('E'),sum(i in heads for i in x),defects(x+x[:1]))
def weight(x):
    return sum(i in one for i in x)
def rot(x,j):
    j%=len(x)
    return x[j:]+x[:j]
def edges(x,rev=False):
    # Apply all the finite-range matrix units, checking both outer neighbours.
    pos=next(j for j,i in enumerate(x) if i in heads)
    for a,b,c in rules:
        if rev:a,b=b,a
        j=(pos-next(i for i,t in enumerate(a) if t in heads))%len(x)
        u=rot(x,j)
        if u[:len(a)]!=a:continue
        if defects((u[-1],)+a+u[len(a):len(a)+1])!=defects((u[-1],)+b+u[len(a):len(a)+1]):continue
        yield rot(b+u[len(a):],-j),c
def legal(n):
    # All words starting at the left marker, by the bond graph only.
    def visit(w,h):
        if len(w)==n+2:
            if h==1 and 'E' in after[w[-1]]:yield w+('E',)
            return
        for t in sorted(after[w[-1]]):
            if t=='E':continue
            if h and t in heads:continue
            yield from visit(w+(t,),h+int(t in heads))
    yield from visit(('S',),0)
def entry(n,w):
    return ('S','F')+('D10',)*w+('D00',)*(n-w)+('E',)
