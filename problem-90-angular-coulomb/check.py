"""Exact compact-range comparison. Standard library, Python >= 3.9."""
from fractions import Fraction as F
if not __debug__:raise SystemExit("assertions required")

def loglo(x):
    # Only applied to x >= 1. Tail of the positive atanh series is discarded.
    assert x>=1
    k=0
    while x>=2:
        x=x/2
        k+=1
    def direct(y):
        z=(y-1)/(y+1)
        return 2*sum(z**j/j for j in range(1,20,2))
    return k*direct(F(2))+direct(x)

def cell(i,N=128,M=64,B=8):
    a=F(i,N)
    b=F(i+1,N)
    # ln(M+a) - E ln r, after splitting |alpha| uniformly into B bins
    ll=sum(loglo((M+a)**2/(b**2+F(3*j*j+3*j+1,12*B*B))) for j in range(B))/(2*B)
    cost=F(M)/(M+a)+sum(m/(m+a)**2 for m in range(1,M+1))
    return ll-cost

def main():
    margins=[cell(i) for i in range(128)]
    assert min(margins)>F(1,100)
    print("All 128 intervals give D(s)>1/100 for 0<=s<=1.")
    print("Smallest certified lower endpoint rounded down to millionths:",int(min(margins)*10**6),"/ 1000000")
    print("Interval index:",margins.index(min(margins)))
    assert loglo(F(1))==0
    # Free Coulomb test. Both polar and azimuthal degeneracies are included.
    for T in [F(2),F(7,2),F(17),F(101,4)]:
        angular=sum((1 if s==0 else 2)*m*max(F(0),T**2/(s+m)**2-1)
                    for s in range(int(T)+1) for m in range(1,int(T)+1))
        radial=sum(T**2-n*n for n in range(1,int(T)+1))
        assert angular==radial<2*T**3/3
    print("Coulomb degeneracies agree at 4 thresholds, including two shell edges.")

if __name__=="__main__":main()
