"""Independent interval check via the pressure-based ODE rather than the polynomial jet system."""
import verify as v
from itertools import permutations
from flint import arb as R, arb_mat, arb_series as S, ctx

def both(rows):
    ctx.cap=11
    u=v.model(list(map(S,rows)))[1]
    t=S(rows[1])
    # Use the 22x22 determinant with density(0) and both pressure traces.
    matrix=[]
    for order in range(7):
        for i in range(order//3+1):
            for j in range(i,(order-i)//2+1):
                orbit=(i,j,order-i-j)
                if orbit==(0,2,4): continue
                terms=sorted(set(permutations(orbit)))
                def moment(fn):
                    return sum((u**a*t**(b+c))*fn(a,b,c) for a,b,c in terms)
                p=moment(lambda a,b,c:2*a-1)
                pt=moment(lambda a,b,c:2*b-1)
                assert p.prec>=11 and pt.prec>=11
                matrix.append([R(len(terms))]+[p[k] for k in range(11)]+[pt[k] for k in range(1,11)])
    assert len(matrix)==22
    det=arb_mat(matrix).det()
    assert det.is_finite() and not det.contains(0)
    print('Pressure determinant',det.str(22))
    ctx.cap=22

if __name__=='__main__':
    v.rank_test=both
    v.centre(R(1)/64)
