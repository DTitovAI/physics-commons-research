"""Exact five-site vertical exchange bound and the triangle entanglement threshold."""
import json
from fractions import Fraction as F
from itertools import product
from flint import fmpz_mat


def verify_chain():
    # Use integer spin-one ladder transfers of weight one, and spin-zero sites
    # on unoccupied dimers. Every SU(2) multiplet on a vertical chain is integer.
    checks=[]
    for mask in range(1,32):
        active=[bool(mask&(1<<i)) for i in range(5)]
        basis=[a for a in product(*[(-1,0,1) if s else (0,) for s in active]) if sum(a)==0]
        ix={a:j for j,a in enumerate(basis)}
        weight=sum((1 if i in (0,4) else 2)*int(s) for i,s in enumerate(active))
        # 48 times [sum of four bonds + (35/24) times the weighted occupancy].
        n=len(basis);matrix=[[0]*n for _ in range(n)]
        for j,a in enumerate(basis):
            matrix[j][j]=35*weight+48*sum(a[i]*a[i+1] for i in range(4))
            for i in range(4):
                if active[i] and active[i+1]:
                    for sign in (-1,1):
                        b=list(a);b[i]+=sign;b[i+1]-=sign
                        if b[i] in (-1,0,1) and b[i+1] in (-1,0,1):
                            matrix[ix[tuple(b)]][j]+=48
        assert matrix==[list(row) for row in zip(*matrix)]
        # Sylvester by exact leading principal determinants, including all
        # multiplicities; the all-singlet kernel is identically zero.
        for k in range(1,n+1):
            assert fmpz_mat([row[:k] for row in matrix[:k]]).det()>0
        checks.append(n)
    G,h=F(63,100),F(9,100)
    large=(1-G-h*F(35,24))/(3*G)
    universal=(1-G-h*F(3,2))/(3*G)
    assert large==F(191,1512)>F(1,8) and universal==F(47,378)
    return dict(vertical_exchange_floor='-35/24 times triplet count',vertical_period_at_least=6,
                nonempty_occupations=len(checks),central_states=sum(checks),largest_block=max(checks),
                exact_positive_leading_minors=sum(checks),
                negativity_necessary_large=str(large),negativity_necessary_all=str(universal))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use ordinary Python assertions.')
    print(json.dumps(verify_chain(),indent=2))
