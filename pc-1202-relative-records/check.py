"""Exact finite tests of the record and intervention construction."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict

def check(ok):
    if not ok:
        raise ArithmeticError("witness failed")

bits=(0,1)
half=Q(1,2)
def swap(v,i,j):
    v[i],v[j]=v[j],v[i]

# Order control enters in |+>. Entries of v represent target, A, B,
# and two external (orthogonal) copy registers.
def run(x,y,a,b,lose=False):
    arms=[]
    for c in bits:
        v=[0,x,y,0,0]
        for j in (1+c,2-c):
            swap(v,0,j)
            v[2+j]^=(a,b)[j-1]*v[j]
        arms.append(tuple(v))
    read=defaultdict(Q)
    for v in arms:
        read[v[1:3]]+=half
    # Alternate final instrument. Reverse only the private exchanges,
    # then apply H to control. |+> preparation and H give amplitudes +/-1/2.
    amp=defaultdict(Q)
    for c,arm in enumerate(arms):
        v=list(arm)
        for j in (2-c,1+c):
            swap(v,0,j)
        check(v[:3]==[0,x,y])
        for d in bits:
            amp[d,tuple(v),c if lose else 0]+=(-1)**(c*d)*half
    out=[sum(p*p for (e,v,k),p in amp.items() if e==d) for d in bits]
    check(sum(out)==1)
    return read,out

def mask(law,gate):
    tab=defaultdict(Q)
    for d,e,r in product(bits,bits,bits):
        if not law[d] or (not gate and e==0):
            continue
        tab[e,r,r^(e*d)]+=law[d]*half*(half if gate else 1)
    check(sum(tab.values())==1)
    return dict(tab)

def marginal(table,columns):
    out=defaultdict(Q)
    for w,p in table.items():
        out[tuple(w[i] for i in columns)]+=p
    return dict(out)

def score(table,key,prop,w):
    cell=[u for u in table if key(u)==key(w)]
    return sum((table[u] for u in cell if prop(u)),Q())/sum(table[u] for u in cell)

def blocks(labels,keys,prob):
    def encode(sig):
        ind={}
        return {w:ind.setdefault(v,len(ind)) for w,v in sig.items()}
    tag=encode(labels)
    yield tag
    while True:
        q=range(max(tag.values())+1)
        refined={}
        for w in tag:
            hist=[]
            for key in keys:
                cell=[u for u in tag if key(u)==key(w)]
                z=sum(prob[u] for u in cell)
                hist.extend(sum((prob[u] for u in cell if tag[u]==j),Q())/z for j in q)
            refined[w]=(tag[w],tuple(hist))
        new=encode(refined)
        if new==tag:
            return
        tag=new
        yield tag

def cutoff_test(tables):
    # Two disjoint known contexts. Only the last bit is a base atom.
    weights={(c,)+w:p for c,t in enumerate(tables) for w,p in t.items()}
    keys=(lambda w:w[:1],lambda w:w[:3])
    steps=list(blocks({w:w[3] for w in weights},keys,weights))
    a,b=(0,0,0,0),(1,0,0,0)
    check(steps[0][a]==steps[0][b] and steps[1][a]==steps[1][b])
    check(steps[2][a]!=steps[2][b])
    def knows(w):
        return score(weights,keys[1],lambda u:u[3]==1,w) in (0,1)
    check(score(weights,keys[0],knows,a)==1)
    check(score(weights,keys[0],knows,b)==half)
    print("positive histories",len(weights),"block counts",[len(set(t.values())) for t in steps])
    check(len(steps)<=len(weights))
    # Reader sees e,r,s but not counterfactual tag c. Some fibres split.
    def decoder(key,lab):
        return all(key(w)!=key(u) or lab[w]==lab[u] for w,u in product(weights,repeat=2))
    check(decoder(lambda w:w[1:],steps[0]))
    check(not decoder(lambda w:w[1:],steps[-1]))
    check(decoder(lambda w:w,steps[-1]))
    # Repeat with an unannounced randomized actual setting.
    mixed={w:p/2 for w,p in weights.items()}
    key=lambda w:w[1:3]
    for w in mixed:
        if w[1]:
            check(score(mixed,key,lambda u:u[2]==u[3],w)==Q(3,4))

def classical_test():
    # All deterministic binary two-input, two-output tables (ordered output pair).
    # Choice x is varied. y is the independent other policy.
    good=hidden=0
    for f in product(range(4),repeat=4):
        def prob(x,y,r):
            return Q(f[2*x+y]==r)
        span=all(prob(1,y,r)-prob(0,y,r)==0 for y in bits for r in range(4))
        check(span==(f[:2]==f[2:]))
        good+=span
    # Uniform laws on pairs of distinct outputs. Test all pairs of policies.
    laws=[{v:half for v in product(bits,repeat=2) if v in (a,b)}
          for a,b in product(product(bits,repeat=2),repeat=2) if a<b]
    for a,b in product(laws,repeat=2):
        joint=(a==b)
        singles=all(marginal(a,[i])==marginal(b,[i]) for i in bits)
        hidden+=int(singles and not joint)
    check(good==16 and hidden==2)
    print("deterministic no-effect tables",good,"of 256, hidden ordered pairs",hidden,"of 36")

def choi_test():
    # Hilbert-Schmidt coefficients in I,X,Y,Z, trace(P_i P_j)=2 delta_ij.
    # J indices input,output. rho=(I+Y)/2 and E_rs=(I+(-1)^(r+s) X)/4.
    # Transposition on the input reverses the Y sign.
    def contract(i,j,r,s):
        return Q((1,0,-1,0)[i]*(1,(-1)**(r+s),0,0)[j],2)
    dirs=list(product(range(4),[1,2,3]))
    events=list(product(bits,repeat=2))
    for i,j in dirs:
        for r in bits:
            check(sum(contract(i,j,r,s) for s in bits)==0)
            check(sum(contract(i,j,s,r) for s in bits)==0)
    nz={(i,j) for i,j in dirs if any(contract(i,j,r,s) for r,s in events)}
    check(nz=={(0,1),(2,1)})
    # J=(II+sign*YX)/2. PSD by eigenvalues and TP by vanishing trace of X.
    for sign in (-1,1):
        law=[(contract(0,0,r,s)+sign*contract(2,1,r,s))/2 for r,s in events]
        check(sum(law)==1 and min(law)==0)
        check((law[0]+law[3])==(1-sign)/2)
    print('qubit TP directions',len(dirs),'visible jointly',len(nz),'visible singly 0')


def main():
    choi_test()
    for x,y,a,b in product(bits,repeat=4):
        read,out=run(x,y,a,b)
        check(sum(w[0]*p for w,p in read.items())==half*y)
        check(sum(w[1]*p for w,p in read.items())==half*x)
        check(out[1]==(half if a*y or b*x else 0))
        check(run(x,y,a,b,True)[1]==[half,half])
    coherent=run(1,1,0,0)[1]
    exposed=run(1,1,1,0)[1]
    check(coherent==[1,0] and exposed==[half,half])
    left,right=mask(coherent,False),mask(exposed,False)
    for j in (1,2):
        check(marginal(left,[j])==marginal(right,[j])=={(0,):half,(1,):half})
    tv=sum(abs(left.get(w,0)-right.get(w,0)) for w in set(left)|set(right))/2
    check(tv==half)
    print("16 controlled routes, two single TV distances 0, joint TV",tv)
    cutoff_test([mask(u,True) for u in (coherent,exposed)])
    classical_test()
    print("finite checks passed")
if __name__=="__main__":
    main()
