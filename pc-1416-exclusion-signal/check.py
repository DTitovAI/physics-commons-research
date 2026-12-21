"""Uniform collision program, intermediate readouts and a coherent transport inequality."""
from itertools import product, combinations
from fractions import Fraction as F
import math, cmath, random

rng=random.Random(1416)
def gate(v,g,i,j=None):
    # Small explicit wavefunction indexed by qubit number, little endian.
    if g=='cz':
        return [(-z if (k>>i)&(k>>j)&1 else z) for k,z in enumerate(v)]
    if g=='swap':
        return [v[k^((1<<i)|(1<<j))] if ((k>>i)^(k>>j))&1 else v[k] for k in range(len(v))]
    if g=='h':
        return [(v[k^(1<<i)]+(-z if (k>>i)&1 else z))/math.sqrt(2) for k,z in enumerate(v)]
    assert g=='t'
    return [z*cmath.exp(1j*math.pi/4) if (k>>i)&1 else z for k,z in enumerate(v)]

def marginal(v,where):
    ans=[0j]*(1<<len(where))
    for k,z in enumerate(v):
        b=sum(((k>>site)&1)<<j for j,site in enumerate(where))
        ans[b]+=z
        if any((k>>i)&1 for i in range(len(v).bit_length()-1) if i not in where):
            assert abs(z)<1e-12
    return ans

def check_program():
    checks=0
    maxerr=0
    for w in range(1,5):
        for _ in range(25):
            gates=[(rng.choice(['h','t']+(['cz'] if i else [])),i)
                   for i in [rng.randrange(w) for _ in range(5)]]
            n=w+len(gates)+2
            m=n*len(gates)
            target=[complex(rng.random(),rng.random()) for i in range(1<<w)]
            norm=sum(abs(x)**2 for x in target)**0.5
            target=[z/norm for z in target]
            physical=target+[0j]*((1<<(n+1))-len(target))
            tags=['off']*m
            bits=[0]*m
            for t,(g,a) in enumerate(gates):
                j=(t+1)*n-1
                tags[j]=g
                bits[j-(a+t)]=1
            delays=[0]*n
            for j in range(m):
                bit=bits[j]
                g=tags[j]
                addresses=[]
                for i in range(n):
                    if g!='off':
                        if bit:
                            physical=gate(physical,g,i,n)
                            addresses.append(i)
                        physical=gate(physical,'swap',i,n)
                    bit,delays[i]=delays[i],bit
                if g!='off':
                    t=j//n
                    _,a=gates[t]
                    assert addresses==[a+t]
                    target=gate(target,g,a,a-1)
                    observed=marginal(physical,list(range(t+1,t+1+w)))
                    err=max(abs(x-y) for x,y in zip(target,observed))
                    maxerr=max(maxerr,err)
                    assert err<2e-12
                    checks+=1
    print('address and logical layer checks',checks,'max amplitude error',format(maxerr,'.2g'))

def inversion_check():
    # Compare all neighboring shuffles with arbitrary noncommuting
    # crossing gates, and compare marginals for every good cut.
    n,m=3,3
    start=[0j]*(1<<(n+m)); start[0]=1.
    for i in range(n+m): start=gate(start,'h',i)
    start=gate(start,'t',1)
    def cross(v,i,j,back=False):
        # i, j are ranks starting at zero. End registers stay labelled.
        a,b=i,n+j
        if not back: return gate(gate(v,'h',a),'cz',a,b)
        return gate(gate(v,'cz',a,b),'h',a)
    def prob(v,i):
        return sum(abs(z)**2 for k,z in enumerate(v) if (k>>i)&1)
    waves={}
    for pos in combinations(range(n+m),n):
        s=''.join('R' if i in pos else 'L' for i in range(n+m))
        v=start
        for j in range(m):
            for i in range(n):
                if pos[n-1-i]-(n-1-i)>j: v=cross(v,i,j)
        waves[s]=v
    full=waves['L'*m+'R'*n]
    count=cuts=0
    for s,v in waves.items():
        for a in range(n+m-1):
            if s[a]==s[a+1]: continue
            b=s[:a]+s[a:a+2][::-1]+s[a+2:]
            i=s[a+2:].count('R'); j=s[:a].count('L')
            u=cross(v,i,j,s[a]=='L')
            assert max(abs(x-y) for x,y in zip(u,waves[b]))<1e-12
            count+=1
        for k in range(1,n+1):
            if 'L' not in s[m+k-1:]:
                assert abs(prob(v,n-k)-prob(full,n-k))<1e-12
                cuts+=1
    print('oriented exchanges',count,'good cuts',cuts)

def drift():
    # Direct matrix test of the diagonal supersolution on the RL/LR block.
    # a=5, b=1/2, h=1/2. Include r=A/B and an invalid r.
    a,b,h=F(5),F(1,2),F(1,2)
    A=a-h
    tested=0
    for r in [F(3,2),F(2),F(4),F(9,2),F(7)]:
        for x in range(5):
            for u,v in product(range(2),repeat=2):
                val=r**(x+u)
                rhs=A*(r**x-val)+A/r*(r**(x+u+v)-val)
                delta=r**(x+v)-val
                if u==v:
                    assert rhs==0
                elif u==1: high=rhs-a*delta
                else: low=rhs-b*delta
                tested+=1
            determinant=high*low-(h*r**x*(r-1))**2
            if r<=F(9,2): assert min(high,low,determinant)>=0
            else: assert determinant<0
    print('exact drift terms',tested,'bad bias rejected')
    # Optimize the determinant at fixed r. Test saturated h=3/4.
    for r in [F(3),F(4),F(5)]:
        x=(a+r*b)/2
        det=(a-x)*(x/r-b)-F(3,4)**2
        assert (det>0)-(det<0)==(r<4)-(r>4)
        for step in range(-12,13):
            z=x+F(step,12)
            assert (a-z)*(z/r-b)-F(3,4)**2==det-(z-x)**2/r
    print('optimized determinant saturated at r=4 for (5,1/2,3/4)')
    for n,m,r in [(10,7,2.),(30,13,4.),(1,1,4.)]:
        gap=float(A)*(1-1/math.sqrt(r))**2
        for t in (0.,1.,50.):
            S=lambda i:1+r**(i-m)+r**((n+i)/2)*math.exp(-gap*t)
            for i in range(1,n+m):
                rhs=float(A)*(S(i-1)-S(i)+(S(i+1)-S(i))/r)
                assert abs(rhs+gap*r**((n+i)/2)*math.exp(-gap*t))<1e-12*S(i)
                if not t: assert S(i)>=r**min(i,n)
    print('boundary and comparison checks passed')

def coherent_test():
    """Independent integration of the full word density with forward and reverse jumps."""
    words=[''.join('R' if i in pos else 'L' for i in range(4))
           for pos in combinations(range(4),2)]
    m=len(words)
    pairs=[]
    for j in range(3):
        pairs.append([(i,words.index(s[:j]+'LR'+s[j+2:]))
                      for i,s in enumerate(words) if s[j:j+2]=='RL'])
    def rhs(t,x):
        y=[0j]*(m*m)
        for j,p in enumerate(pairs):
            z=.75*cmath.exp(1j*(j+t))
            a=5.25+.25*math.cos(j+t)
            b=.25+.25*math.sin(j+2*t)
            for u,v in p:
                for l in range(m):
                    y[v*m+l]+=-1j*z*x[u*m+l]
                    y[u*m+l]+=-1j*z.conjugate()*x[v*m+l]
                    y[l*m+u]+=1j*z*x[l*m+v]
                    y[l*m+v]+=1j*z.conjugate()*x[l*m+u]
                    for h,rate in ((u,a),(v,b)):
                        y[h*m+l]-=.5*rate*x[h*m+l]
                        y[l*m+h]-=.5*rate*x[l*m+h]
                for uu,vv in p:
                    y[v*m+vv]+=a*x[u*m+uu]
                    y[u*m+uu]+=b*x[v*m+vv]
        return y
    def do(h):
        x=[0j]*(m*m)
        x[0]=1.
        add=lambda x,scale,f:[u+scale*v for u,v in zip(x,f)]
        for j in range(round(5/h)):
            t=j*h
            f=rhs(t,x)
            g=rhs(t+h/2,add(x,h/2,f))
            l=rhs(t+h/2,add(x,h/2,g))
            z=rhs(t+h,add(x,h,l))
            x=[v+h*(f1+2*f2+2*f3+f4)/6 for v,f1,f2,f3,f4 in zip(x,f,g,l,z)]
            diag=[x[i*(m+1)].real for i in range(m)]
            assert abs(sum(diag)-1)<1e-10 and min(diag)>-1e-10
            for i in range(1,4):
                fi=sum(v*4**s[:i].count('R') for s,v in zip(words,diag))
                assert fi<=1+4**(i-2)+4**((2+i)/2)*math.exp(-7*(t+h)/8)+1e-10
        return 1-diag[words.index('LLRR')]
    u,v=do(1/50),do(1/100)
    assert abs(u-v)<1e-7 and v<=(1+16*math.exp(-35/8))/3
    print('forward/reverse/coherent flow at t=5, suffix failure',round(v,6),'bound',round((1+16*math.exp(-35/8))/3,6))

if __name__=='__main__':
    drift()
    inversion_check()
    check_program()
    coherent_test()

def static_checks():
    from itertools import product
    from math import pi,sin,cos
    from cmath import exp
    tests=0
    for w in (1,2,3,4):
        for T in range(1,6):
            n=w+T
            for prog in product(range(1,w+1),repeat=T):
                pos=[]
                for t,address in enumerate(prog,1):
                    row=address+t-1
                    j=n*t
                    # R has already crossed L_1 through L_{j-1}.
                    bond=n-row+1+(j-1)
                    assert 1<=bond<n*(T+1)
                    assert bond==(t+1)*n-t+1-address
                    pos.append(bond)
                assert all(b-a>=n-w for a,b in zip(pos,pos[1:]))
                tests+=1
    def accept(angles):
        ratio=1
        for v in angles:ratio*=exp(1j*(pi/4+v))
        return abs(1-ratio)**2/4
    for th in (1.e-5,.01,.1):
        for size in (2,10,18):
            assert abs(abs(accept([th]*size)-.5)-abs(sin(th*size))/2)<1.e-12
        p=sum(accept(a) for a in product([th,-th],repeat=8))/256
        assert abs(p-(1-cos(th)**8)/2)<1.e-12 and p<=8*th**2
    print('static-error addresses',tests,'and phase laws passed')
if __name__=='__main__':static_checks()
