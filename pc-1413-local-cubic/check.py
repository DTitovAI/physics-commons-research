"""Finite consistency checks. Use python3 -I -B check.py with assertions enabled."""
from fractions import Fraction as F
from itertools import product
from math import comb, sqrt
from collections import defaultdict

def bit(k):
    return bin(k).count("1")&1

def sign(x):
    return 1-2*(x&1)

def parity_channels():
    # Test projectors on |++> or an unreported reset to |Psi+>.
    states=[[1,1,1,1],[0,1,1,0]]
    for e in (0,1):
        idx=[i for i in range(4) if bit(i)==e]
        for psi in states:
            assert psi[idx[0]]==psi[idx[1]]
    assert [sum(a*a for i,a in enumerate(v) if not bit(i)) for v in states]==[2,0]
    print('relative parity blocks checked')

def direct():
    # q=2. Each variable has one root and several separate physical copies.
    # Terms x, y, xy. Offsets are relative to roots, a star for simplicity.
    q=2
    groups=[[0,1,2,5,6],[3,4,7,8]]
    gates=((1,2),(4,7),(5,6,8))
    pairs=[(g[0],g[1]) for g in gates]
    t=9
    # A direct real state vector over the physical strings after diagonal gates.
    images=defaultdict(dict)
    for w in range(1<<t):
        u=[(w>>i)&1 for i in range(t)]
        y=tuple(u[i]^u[g[0]] for g in groups for i in g[1:])
        phase=sign(sum(all(u[i] for i in g) for g in gates))
        images[y][w]=phase
    assert len(images)==1<<(t-q)
    count=0
    for y,states in images.items():
        ref=min(states,key=lambda w: (w&1)+((w>>3)&1))
        assert ref&9==0
        u=[(ref>>i)&1 for i in range(t)]
        a,b,c=[int(u[i]==u[j]) for i,j in pairs]
        # (x xor u5) (y xor u8) implies two lower order terms.
        A,B,C=a^(c&u[8]),b^(c&u[5]),c
        probs=[0]*4
        for k in range(1<<t):
            amp=sum(phase*sign(bit(w&k)) for w,phase in states.items())
            z=sum((sum((k>>i)&1 for i in g)%2)<<j for j,g in enumerate(groups))
            probs[z]+=amp*amp
        for z in range(4):
            wanted=sum(sign(A*x+B*y+C*x*y+x*(z&1)+y*(z>>1)) for x,y in product([0,1],repeat=2))
            assert F(probs[z],1<<(t+q))==F(wanted*wanted,16)
        count+=1
    print('all physical X outcomes checked for',count,'syndromes on 9 data sites')

def dist(n,bias):
    return sum(comb(n,k)*abs((1+bias)**k*(1-bias)**(n-k)-1)
               for k in range(n+1))/2**(n+1)

def coefficients(q,r,eta,return_law=False):
    # Integrate over independent offsets of the nonduplicated occurrence bits
    # and the first bit of each pair. Expand terms by Boolean evaluation.
    terms=[x for x in range(1,1<<q) if bin(x).count('1')<=3]
    law={0:F(1)}
    for S in terms:
        factor=defaultdict(F)
        factor[0]+=(1+eta)/2
        masks=[i for i in range(1<<q) if i&S==i]
        for offset in masks:
            poly=0
            for i,T in enumerate(terms):
                if T&S==T and (S^T)&offset==(S^T):
                    poly|=1<<i
            assert poly>>(terms.index(S))&1
            factor[poly]+=(1-eta)/2/len(masks)
        for _ in range(r):
            new=defaultdict(F)
            for x,p in law.items():
                for y,h in factor.items():new[x^y]+=p*h
            law=new
    M=len(terms)
    tv=sum(abs(law.get(i,0)-F(1,1<<M)) for i in range(1<<M))/2
    assert sum(law.values())==1
    assert dist(comb(q,3),eta**r)<=tv<=dist(M,eta**r)
    if eta==0:assert tv==0
    if eta==1:assert tv==1-F(1,1<<M)
    return (tv,law,terms) if return_law else tv

def moments(q):
    # The vector of all square-free degree 1..3 coefficients is uniform.
    Q=2**q
    S=[j for j in range(1,Q) if bin(j).count('1')<=3]
    vals=[sum(1<<k for k,t in enumerate(S) if x&t==t)for x in range(Q)]
    d=1<<len(S)
    X=[]
    for f in range(d):
        vals0=[sign(bit(m&f)) for m in vals]
        amp=[sum(t*sign(bit(z&x)) for x,t in enumerate(vals0)) for z in range(Q)]
        assert sum(a*a for a in amp)==Q**2
        X.append([a*a for a in amp])
    assert sum(x[0] for x in X)==Q*d
    assert F(sum(x[0]**2 for x in X),Q**2*d)==3-F(2,Q)
    for z in range(1,Q):
        assert F(sum(x[0]*x[z] for x in X),Q**2*d)==1-F(2,Q)
    third=F(sum(x[0]**3 for x in X),Q**3*d)
    assert third<=15
    tv=F(sum(abs((Q-1)*x[0]-sum(x[1:])) for x in X),2*d*Q*(Q-1))
    assert tv>=F(1,15)
    print('q',q,'polynomials',d,'third moment',third,'TV vs uniform nonzero shift',tv)

def majority(h,p):
    return sum(comb(h,j)*p**j*(1-p)**(h-j) for j in range(h//2+1,h+1))

def detector():
    # Project a general coherent two-amplitude root and Z-zero helpers onto XX
    # differences. Test every offset, flip vector and positive/negative bias.
    for h in (1,3,5,7):
        for p in (F(0),F(1,5),F(1,2)):
            err=majority(h,p)
            for s in range(0,1<<h,2):
                for root in (0,1):
                    bits=s^((1<<h)-1 if root else 0)
                    mass=F(0)
                    for mask in range(1<<h):
                        count=bin(mask).count('1')
                        decoded=bin(bits^mask^s).count('1')>h//2
                        if decoded!=root:mass+=p**count*(1-p)**(h-count)
                    assert mass==err
    print('detector offsets and phase flips checked')


def damping():
    # Unnormalized branch amplitudes of A,B after X_B and CNOT, initial |++>.
    for eta in (0.,.125,.5,.95,1.):
        branches=[]
        for d in ([1,sqrt(1-eta)],[sqrt(eta),0]):
            branches.append([d[1^a^b]/2 for a,b in product(range(2),repeat=2)])
        for b in (0,1):
            block=[b,3^b]
            mass=(1+(2*b-1)*eta)/2
            for i in block:
                for j in block:
                    assert abs(sum(v[i]*v[j] for v in branches)-mass/2)<1e-12
    print('Kraus calculation checked on both parity blocks for five relaxation strengths')

def joint():
    q=3
    samples=0
    for r in (1,6):
        df, law,terms=coefficients(q,r,F(1,2),True)
        for h,p in [(1,F(0)),(1,F(1,4)),(3,F(1,4)),(71,F(1,4)),(5,F(1,2))]:
            e=majority(h,p)
            lengths=[24*r+1,25*r+2,26*r+1]
            alpha=[(1-(1-2*e)**mi)/2 for mi in lengths]
            vlaw=[F(1)]*8
            for v in range(8):
                for j,t in enumerate(alpha):
                    vlaw[v]*=t if v&(1<<j) else 1-t
            u=1-vlaw[0]
            den=max(w.denominator for w in vlaw)
            vi=[int(w*den) for w in vlaw]
            assert sum(vi)==den
            lden=max(128,max(t.denominator for t in law.values()))
            assert all(lden%t.denominator==0 for t in law.values())
            total=0
            for f in range(128):
                phases=[sign(sum((f>>i)&1 for i,a in enumerate(terms) if x&a==a)) for x in range(8)]
                ideal=[F(sum(c*sign(bit(x&z)) for x,c in enumerate(phases))**2,64) for z in range(8)]
                for z in range(8):
                    noisy=sum(vi[v]*int(64*ideal[v^z]) for v in range(8))
                    total+=abs(int(law.get(f,0)*lden)*noisy-int(64*ideal[z])*(lden//128)*den)
                    samples+=1
            d=F(total,128*den*lden)
            assert max(df,u/30)<=d<=df+u
            if p==0:assert d==df
            if p==F(1,2):assert len(set(vlaw))==1
            print('joint q=3 r=%d h=%d p=%s TV=%.9f u=%.9f'%(r,h,p,float(d),float(u)))
    print('exact joint probability comparisons',samples)


def fault_order():
    # If a full reset acts *after* the CNOT, conditioning on parity pins A.
    # With the actual order, even a full reset preserves interference.
    good=[0,1,1,0]
    bad=[1,0,1,0]
    def xparity(state):
        masses=[0,0]
        for s in (0,1):
            v=[a if bit(i)==s else 0 for i,a in enumerate(state)]
            for t in range(4):
                amp=sum(a*sign(bit(i&t)) for i,a in enumerate(v))
                masses[bit(t)]+=amp**2
        return F(masses[1],sum(masses))
    assert xparity(good)==0 and xparity(bad)==F(1,2)
    print('reset ordering negative control, odd X parity 0 vs 1/2')

if __name__=='__main__':
    fault_order()
    damping()
    joint()
    parity_channels()
    direct()
    for r in (1,2,3,6):
        vals=[coefficients(3,r,p) for p in [F(0),F(1,2),F(1)]]
        print('q 3, repetitions',r,'TV for reset 0, 1/2, 1',*map(float,vals))
    for q in (1,2,3,4):moments(q)
    detector()
    assert F(1,12)-F(100,3072)>F(1,24) and F(1,5)+F(6,5*32)<F(1,4)
    print('counting slack checked')
