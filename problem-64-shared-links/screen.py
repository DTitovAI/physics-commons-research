"""Finite exact search over individual K4 probe monomials. Does not call the benchmark."""
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
from math import prod,factorial
from collections import Counter
pairs=list(combinations(range(4),2))
def probes():
    return [tuple(row.count(i) for i in range(6)) for m in range(1,5)
            for row in combinations_with_replacement(range(6),m)]
def run(n,weights,R,K):
    # Each moment scaled by D is integral. Pairings at a site use a strictly descending list
    # of positive factors n+d-2. Degrees at other sites never increase.
    D=prod(n+2*i for i in range((K+8)//2))**4
    @lru_cache(None)
    def free(a):
        if not any(a):
            return D
        deg=[sum(a[k] for k,e in enumerate(pairs) if i in e) for i in range(4)]
        if any(v%2 for v in deg):
            return 0
        i=min((j for j in range(4) if deg[j]),key=deg.__getitem__)
        row=list(a)
        q=next(k for k,e in enumerate(pairs) if i in e and row[k])
        j=sum(pairs[q])-i
        row[q]-=1
        value=0
        for k,e in enumerate(pairs):
            if i not in e or not row[k]:
                continue
            t=sum(e)-i
            b=row.copy()
            b[k]-=1
            if t!=j:
                b[pairs.index(tuple(sorted((t,j))))]+=1
            value+=row[k]*free(tuple(b))
        quotient,rem=divmod(value,n+deg[i]-2)
        assert rem==0
        return quotient
    @lru_cache(None)
    def power(a,l):
        if not l:
            return free(a)
        return sum(weights[j]*power(a[:j]+(a[j]+1,)+a[j+1:],l-1)
                   for j in range(6))
    @lru_cache(None)
    def value(a):
        return sum(power(a,l)*R**(K+1-l)*(factorial(K+1)//factorial(l)) for l in range(K+1))
    S=sum(weights)
    tail=D*3**((S+R-1)//R)*S**(K+1)
    zero=(0,)*6
    Z=value(zero)
    counts=Counter()
    closest=None
    for a,b in combinations_with_replacement(probes(),2):
        A,B=value(a),value(b)
        C=value(tuple(x+y for x,y in zip(a,b)))
        lo=C*Z-(A+tail)*(B+tail)
        hi=(C+tail)*(Z+tail)-A*B
        if hi<0:
            print('NEGATIVE CANDIDATE',a,b)
        counts['positive' if lo>0 else 'negative' if hi<0 else 'undecided']+=1
        closest=min(closest or (hi,a,b),(hi,a,b))
    print('n',n,'numerators',weights,'denominator',R,'K',K,'tested',sum(counts.values()),dict(counts),
          'minimum numerator upper endpoint divided by truncated Z squared',closest[0]/Z**2,'probes',closest[1:],flush=True)
    for f in (free,power,value): f.cache_clear()
for n in (3,5,11):
    for weights,R in [((1,2,4,3,1,5),128),((3,5,1,2,7,1),128)]:
        run(n,weights,R,11)
