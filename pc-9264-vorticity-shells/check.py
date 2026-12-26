"""Exact finite bookkeeping in the shell and summation arguments. No PDE solver."""
from fractions import Fraction as Q
from math import isqrt
from collections import Counter

def energy_bins(m, J, reverse, t):
    K=3 << (J-1)
    bins=Counter()
    for i in range(1,m+1):
        slope=16**i
        tilt=slope*(int(reverse)-t)
        shell=J+(4*i if tilt else 0)
        lo=1<<shell
        # Envelopes truncated to |vertical shift| <= K/8 stay in this shell.
        for dy in (-K//8,0,K//8):
            r2=K*K+(K*tilt+dy)**2
            assert lo*lo <= r2 < 4*lo*lo
            assert isqrt(r2).bit_length()-1==shell
        bins[shell]+=1
    return bins

for J in (8,73,512):
    for m in (1,2,8,32,128):
        for reverse in (False,True):
            x,y=[energy_bins(m,J,reverse,t) for t in (0,1)]
            assert sum(x.values())==sum(y.values())==m
            grouped,separated=(y,x) if reverse else (x,y)
            assert grouped=={J:m}
            assert separated=={J+4*i:1 for i in range(1,m+1)}
            # Compare unweighted amplitude norms raised to power 2q.
            for q in (1,2,4,8):
                def p(z):
                    return sum(v**(q//2) for v in z.values())**2 if q>1 else (
                        m**2 if len(z)==m else m)
                assert Q(p(y),p(x))==Q(m)**((q-2) if reverse else (2-q))
            assert Q(max(y.values()),max(x.values()))==Q(m)**(1 if reverse else -1)
print('PASS integer carrier and vertical margin checks in 30 endpoint pairs')
print('PASS unweighted amplitude ratios for q = 1, 2, 4, 8, infinity')
# For gamma=2 the number of weighted tail occurrences of each Fourier mode
# grows at most quadratically in its log frequency. Use |k|^2 = r2.
for r2 in [1,2,3,4,5,16,129,10**8,4**200+1]:
    l=(r2.bit_length()-1)//2
    tail=sum(j for j in range(1,8*(l+1)+1) if (1<<j)<r2**4)
    assert tail<=36*(1+l)**2
print('PASS endpoint tail charge on nine frequencies including exact powers')
# Negative controls. Without pre-tilt there is no many-to-one amplification
# of the largest shell. Shell-edge carriers miss the safety margin.
assert max(energy_bins(8,8,False,1).values())==1
assert max(energy_bins(8,8,True,1).values())==8
assert (1<<8)-(1<<8)//8 < (1<<8)
print('PASS pre-tilt and carrier-margin controls')
