"""Exact diagnostic oracles, separate from the interval proof. Python 3.9+."""
import sys, subprocess, random, math, itertools, importlib.util
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter

here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('cover',here/'audit.py')
audit=importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)
require=audit.require
P=6
class S:
    # Truncated formal power series over the rationals.
    def __init__(self,x):
        self.c=(x.c if isinstance(x,S) else (list(map(Q,x)) if isinstance(x,list)
                 else [Q(x)]+[Q(0)]*P))
    def __add__(self,y):
        return S([a+b for a,b in zip(self.c,S(y).c)])
    __radd__=__add__
    def __neg__(self):return S([-x for x in self.c])
    def __sub__(self,y):return self+-S(y)
    def __rsub__(self,y):return S(y)+-self
    def __mul__(self,y):
        a,b=self.c,S(y).c
        return S([sum(a[i]*b[j-i] for i in range(j+1)) for j in range(P+1)])
    __rmul__=__mul__
    def power(self,p):
        # Rational powers needed below, via the binomial theorem.
        c=self.c[0]
        if p.denominator==2:
            a=Q(math.isqrt(c.numerator),math.isqrt(c.denominator))
            require(a*a==c,'irrational start')
        else:a=c
        u=(self-c)*(1/c)
        term=total=S(1)
        for j in range(1,P+1):
            term=term*u*((p+1-j)/j)
            total=total+term
        return total*a**p.numerator
    def __truediv__(self,y):return self*S(y).power(Q(-1))
    def __rtruediv__(self,y):return S(y)*self.power(Q(-1))

def solve(fun,vals):
    y=list(map(S,vals))
    for n in range(1,P+1):
        dy=fun(*y)
        for x,k in zip(y,dy): x.c[n]=k.c[n-1]/n
    return y

def polar(s,rho,M,h0,v0):
    # True radius and radial velocity, no eccentricity variables.
    def fun(r,v,h,c,b):
        iW3=(1+2*rho*r*c+rho*r*rho*r).power(Q(-3,2))
        L=(1-iW3)/(rho*r) if rho else 3*c
        dt=r*r/(h-s*r*r)
        return [dt*v,dt*(h*h/(r*r*r)-1/(r*r)+s*s*r*M*(c*L-iW3)),
                -dt*s*s*r*r*M*b*L,-b,c]
    r,v,h,c,b=solve(fun,[1,v0,h0,1,0])
    X=h*h/r-1
    return [h,c*X+b*h*v,(b*X-c*h*v)/s,c,b]

def lifted(s,rho,M,x0,y0):
    # Unshifted second-order Levi-Civita equation with direct differences.
    def fun(u,v,x,y):
        r=u*u+v*v
        X=u*u-v*v
        T=1+2*rho*X+rho*rho*r*r
        inv=T.power(Q(-1,2))
        inv3=inv*inv*inv
        H=(1-inv3)/rho if rho else 3*X
        U=(inv-1+rho*X)/(rho*rho) if rho else (3*X*X-r*r)/2
        G=-(1+2*s)+s*s*(3*r*r+2*M*(U-r*r*inv3))
        K=2*s*s*M*r*H
        return [x,y,(G+K)*u+4*s*r*y,(G-K)*v-4*s*r*x]
    u,v,x,y=solve(fun,[1,0,x0,y0])
    z=Q(4,3)*s*(u*u+v*v)
    return [u,v,x-z*v,y+z*u]

def encode(v):
    return ' '.join('%d %d'%(Q(x).numerator,Q(x).denominator) for x in v)
def value(xs,pt,eps):
    return xs[0]+sum(a*b for a,b in zip(xs[1:4],pt))+xs[4]*eps
def exact_input(x):
    return Q.from_float(float(x))
def check_model(row,x,y,index):
    pts=list(itertools.product((-1,1),repeat=3))+[(Q(-1,3),Q(2,5),Q(1,7)),(0,0,0)]
    for pt in pts:
        z=row[5*index:5*index+5]
        l,h=value(z,pt,-1),value(z,pt,1)
        for i,j in itertools.product((-1,1),repeat=2):
            a,b=value(x,pt,i),value(y,pt,j)
            if index==4:
                require(0<=h and max(0,l)**2<=b<=h*h,'affine root')
            else:
                v=(a+b,a-b,a*b,a/b)[index]
                require(l<=v<=h,'affine arithmetic')

def start(row,arc,t,d,R):
    s=t**3; rho=d*t*t; M=1-d**3; p=s*R*R
    D=R*(2-R)-2*p+(1+2*M/(1+rho*R))*p**2
    require(D>0,'positive speed')
    boxes=list(zip(row[::2],row[1::2]))
    def contains(i,v):
        a,b=boxes[i]
        require(a<=v<=b,'initial state')
    for i,v in enumerate((s,rho,M)): contains(i,v)
    def shifted(i,z,k):
        a,b=boxes[i]
        require(b>=z and max(a-z,0)**2<=k<=(b-z)**2,'radical')
    if arc:
        shifted(3,p,D)
        shifted(4,(D+p*p)/R-1,4*p*p*D/(R*R))
        for i,x in enumerate((0,1,0),5): contains(i,x)
    else:
        shifted(3,0,R);contains(4,0);contains(5,0)
        # (b^2 R - D - 16 p^2/9) should enclose (8p/3) sqrt(D).
        a,b=boxes[6]
        A,B=(x*x*R-D-Q(16,9)*p*p for x in (a,b))
        require(a>0 and B>=0 and max(A,0)**2<=Q(64,9)*p*p*D<=B**2,'shifted velocity')

def probes():
    rng=random.Random(2872)
    for k in range(64):
        def line(exp,base):
            return [math.ldexp(n,exp-35) for n in
                    [base*2**35+rng.randrange(-2**34,2**34)]+
                    [rng.randrange(-2**31,2**31) for _ in range(3)]+[rng.randrange(2**29)]]
        x=line((-1000,-40,0,32)[k%4],rng.choice((-2,0,1)))
        y=line((-70,-17,0,28)[k//4%4],1)
        yield 'M '+' '.join(map(repr,x+y)),(list(map(exact_input,x)),list(map(exact_input,y)))
    for arc in (0,1):
        for t,d,R in itertools.product(map(Q,('0','.35','.53','.545','.56')),
                                       map(Q,('0','.4','.6','.8')),
                                       sorted({x for r in audit.ROOTS for x in r[2]})):
            yield 'S %d '%arc+encode([t,d,R]),(arc,t,d,R)
    for arc in (0,1):
        for s,rho,M in ((Q(1,27),Q(0),Q(1)),(Q(1,8),Q(1,8),Q(7,8)),
                        (Q(1,64),Q(1,20),Q(61,125))):
            for v in (0,Q(1,5)):
                oracle=polar(s,rho,M,Q(9,10),v) if arc else lifted(s,rho,M,v,Q(3,4))
                y=[x.c[0] for x in oracle]
                yield 'J %d %d '%(arc,P)+encode(y+[s,rho,M]),[x.c[j] for j in range(P+1) for x in oracle]

def controls():
    raw=(here/'cover-a.txt').read_text().splitlines()
    def bad(lines):
        try:audit.audit_lines(lines)
        except ValueError:return
        raise AssertionError('bad trace accepted')
    i=next(k for k,s in enumerate(raw) if s.startswith('1 -1 ') and ' I ' in s)
    bad(raw[:i]+raw[i+1:]);bad(raw+[raw[i]])
    changes=[' '.join(raw[i].split()[:-1]+['-1']),' '.join(raw[i].split()[:3]+['E','1'])]
    for alt in changes:bad(raw[:i]+[alt]+raw[i+1:])
    print('PASS rejected missing, duplicate, negative-margin and false-exclusion leaves')

if __name__=='__main__':
    cases=list(probes())
    data='\n'.join(x for x,_ in cases)+'\n'
    out=subprocess.run([sys.argv[1]],input=data,text=True,capture_output=True,check=True)
    lines=out.stdout.splitlines()
    require(len(lines)==len(cases),'probe count')
    count=Counter()
    for line,(cmd,ref) in zip(lines,cases):
        row=list(map(lambda v: Q.from_float(float.fromhex(v)),line.split()))
        count[cmd[0]]+=1
        if cmd.startswith('J'):
            require(len(row)==2*len(ref),'jet length')
            for a,x,b in zip(row[::2],ref,row[1::2]):
                require(a<=x<=b,'independent differential equation')
            count['coeffs']+=len(ref)
            # Remove -Q*A in Z' or -5*s^2*r^2/9 in z, at the first step.
            # Our seeds have initial r=1, c=1 (angle) or u=1, v=0 (flight).
            arc=int(cmd.split()[1])
            n=5 if arc else 4
            s=Q(*map(int,cmd.split()[3+2*n:5+2*n]))
            change=ref[1]/(ref[0]-s) if arc else Q(5,9)*s*s
            wrong=ref[n+2]+change
            require(not (row[2*(n+2)]<=wrong<=row[2*(n+2)+1]),'omitted term escaped')
            count['mutations']+=1
        elif cmd.startswith('M'):
            require(len(row)==25,'model length')
            for i in range(5):check_model(row,*ref,i)
        else:start(row,*ref)
    print('PASS exact arithmetic tests',count['M']*5*40,'initial states',count['S'],
          'ODE series',count['J'],'rational coefficients',count['coeffs'])
    print('PASS detected omitted field terms',count['mutations'])
    controls()
    # A reciprocal slope outside the arithmetic guard must stop the run.
    o=subprocess.run([sys.argv[1]],input='M 1 0 0 0 0 1e-27 0 0 0 0\n',text=True,capture_output=True)
    require(o.returncode==2,'magnitude guard')
    print('PASS rejected oversized reciprocal slope')
