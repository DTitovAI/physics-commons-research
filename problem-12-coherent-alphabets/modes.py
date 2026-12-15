"""Small exact checks for the modal type estimate in search.md."""
from itertools import product
from math import factorial, prod

if not __debug__:
    raise SystemExit("Enable assertions")

def counts(n,r):
    if r==1:
        yield (n,)
    else:
        for i in range(n+1):
            for other in counts(n-i,r-1):
                yield (i,)+other

cases=0
for r in range(1,5):
    for n in [1,2,4,7,12,19]:
        possibilities=[(x,factorial(n)//prod(factorial(v) for v in x)) for x in counts(n,r)]
        for freqs in product((1,3,41), repeat=r):
            total=sum(freqs)
            score,x=max((c*prod(v**k for k,v in zip(x,freqs)),x) for x,c in possibilities)
            assert score*(n+1)**3>=total**n
            assert all(y*total<=w*(n+r) for y,w in zip(x,freqs))
            assert sum(abs(y*total-w*n) for y,w in zip(x,freqs))<=2*r*total
            cases+=1
print(cases, "exact modal type tests passed (alphabet sizes 1 to 4).")
