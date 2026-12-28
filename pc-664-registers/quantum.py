"""Small complex-valued tests. Neither an interval proof nor the official verifier."""
import model as m
from math import pi
import cmath
from fractions import Fraction
T=144
theta=sum(Fraction(bin(i).count('1')%2,2**(i+1)) for i in range(T))
def unit(x):
    return cmath.exp((2j*pi)*float(x%1))
def s(u):
    return bin(u).count('1')

def test_state(n,w):
    x=m.entry(n,w); a=x
    words=[]; phases=[]; total=0
    while True:
        words.append(x)
        phases.append(total)
        (x,c),=m.edges(x)
        total+=c
        if x==a:break
    size=len(words)
    assert len(set(words))==size
    twist=unit(theta)
    err=0
    for k in {0,1,size//3,size-4}:
        angle=(total*theta+k)/size
        eig=unit(angle)
        amp={x:unit(p*theta-j*angle) for j,(x,p) in enumerate(zip(words,phases))}
        # Undo one hop and add the reverse term at each vertex, without gauge fixing.
        for i,x in enumerate(words):
            y=words[i-1]
            z=words[(i+1)%size]
            lhs=(twist**((phases[i]-phases[i-1])%total))*amp[y]+(twist**(-((phases[(i+1)%size]-phases[i])%total)))*amp[z]
            err=max(err,abs(lhs-2*eig.real*amp[x]))
        # Momentum must be scalar since one sweep of all x and y translates by one.
        tr=amp[m.rot(a,1)]/amp[a]
        assert abs(tr**(n+3)-1)<1e-10
        for x in words[::31]:assert abs(amp[m.rot(x,1)]-tr*amp[x])<1e-10
    assert err<1e-11
    print('orbit n,w',n,w,'ring words',size,'wave and translation checks pass')

def carries(n,x,y):
    return sum(((x>>j)&1)*(y>>(j+1)) for j in range(n))

def phase(n,x,y,pos):
    return sum(s(j) for j in range(y))+carries(n,x,y)+s(y%(1<<pos))
def phase_test():
    # Compare an explicit sum over common high bits with the closed product.
    n=8;m0=3
    runs=0;err=0.
    for a in range(n-m0):
        h=n-m0-a
        for dx,dx2 in [(1,2),(5,6),(0,0)]:
            for dy,dy2 in [(1,1),(3,4),(5,3)]:
                if dx==dx2 and dy==dy2:continue
                u=((1<<a)-1)//2
                mask=((1<<n)-1)^(((1<<m0)-1)<<a)
                x=(173&mask)|(dx<<a);xx=(173&mask)|(dx2<<a)
                d=(dy2-dy)<<a
                b=sum((((xx>>j)&1)-((x>>j)&1))*(1<<(a+m0-j-1)) for j in range(a,a+m0))
                for pos in [a,a+m0,n]:
                    vals=[]
                    for H in range(1<<h):
                        y=u+(dy<<a)+(H<<(a+m0))
                        yy=y+d
                        v=phase(n,xx,yy,pos)-phase(n,x,y,pos)
                        dt=(2*n+6)*d-2*(s(yy)-s(y))
                        if H==0:v0=v;dt0=dt
                        assert dt==dt0 and v-v0==d*s(H)+b*H
                        vals.append(unit((v-v0)*theta))
                    f=1.
                    for j in range(h):f*=(1+unit((d+b*2**j)*theta))/2
                    err=max(err,abs(sum(vals)/len(vals)-f))
                    runs+=1
    assert err<1e-11
    print('high-bit factorizations',runs,'agreement < 1e-11')

def run_ticks(n,x,use_carry):
    # Replay the actual local transitions through one inner register cycle.
    word=('S','F')+tuple('D'+str((x>>j)&1)+'0' for j in range(n))+('E',)
    phases=[];p=0
    while len(phases)<1<<n:
        if word[1]=='F':
            assert sum(int(u[2])<<j for j,u in enumerate(word[2:-1]))==len(phases)
            phases.append(p)
        (v,z),=m.edges(word)
        if use_carry or 'C' not in word:p+=z
        word=v
    return phases
def negative():
    # Set the C phase to one. Over the common y, the two x words now have
    # identical phase after removing a constant. The high-bit sum equals 1.
    x=1;xx=2
    for n in range(3,8):
        for use in [False,True]:
            p,q=(run_ticks(n,t,use) for t in [x,xx])
            vals=[q[j]-p[j] for j in range(0,1<<n,4)]
            assert vals==[(-h if use else 0) for h in range(1<<(n-2))]
            coherence=abs(sum(unit(j*theta) for j in vals)/len(vals))
            if use:assert coherence<0.9
            else:assert coherence==1
    print('dropping the carry phase eliminates the high-bit cancellation for the exchange 10 to 01')

def packet():
    def f(t):
        if t<0 or t>1:return 0.
        return t*t*(1-t)*(1-t)
    for length in [64,128,256,512,1024]:
        d=sum(f(j/length)**2 for j in range(length+1))
        for k in [1,1j]:
            resid=sum(abs(k*f((j-1)/length)+k.conjugate()*f((j+1)/length)-2*k.real*f(j/length))**2 for j in range(-1,length+2))
            assert (resid/d)**.5*length**(2 if k==1 else 1)<30
    print('five packet lengths pass the linear and quadratic residual scalings')
if __name__=='__main__':
    assert __debug__
    for n in (2,3,4,5):test_state(n,n//2)
    phase_test();negative();packet()
