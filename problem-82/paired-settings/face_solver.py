"""Direct probabilities on the face determined by exact zero cells and CH equality."""
from itertools import product
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from paired_heralds import certify, simplex_strings


def exact_on_face(pairs, moments):
    m,n = len(pairs),len(pairs[0])
    raw = np.asarray(pairs, dtype=object)
    allowed = raw != 0
    all_strings = np.asarray(list(product(range(3),repeat=m)),dtype=np.int8)
    # Whether each Bob outcome is compatible with a given complete Alice record.
    possible = np.ones((len(all_strings),n,3),dtype=bool)
    for x in range(m):
        possible &= allowed[x].transpose(1,0,2)[all_strings[:,x]]
    ch = (raw[0,0,0,0]+raw[0,1,0,0]+raw[1,0,0,0]-raw[1,1,0,0]
          -sum(raw[0,0,0,:])-sum(raw[0,0,:,0]))
    if ch == 0:
        a0,a1 = all_strings[:,0] == 0,all_strings[:,1] == 0
        y0 = np.asarray(a0 != a1, dtype=int)
        for b in range(3):
            possible[np.arange(len(all_strings)),y0,b] &= (a0 == (b == 0))
    compatible = np.all(np.any(possible,axis=2),axis=1)
    lean = all_strings[:,:max(1,m-2)]
    preferred = ((lean==0).sum(1)==0) | ((lean==1).sum(1)==0)
    target = np.asarray(raw,dtype=float).ravel()
    seed = np.random.default_rng(112871).random(len(all_strings))
    pool = set()
    for fraction in [.09,.3,1.0]:
        selected = compatible & (preferred | (seed < fraction))
        strings = all_strings[selected]
        count = len(strings)
        if count == 0:
            continue
        i,y,b = np.nonzero(possible[selected])
        columns = np.arange(len(i))+count
        cells = m*n*9
        rr,cc,vv = [],[],[]
        for x in range(m):
            rr.append(((x*n+y)*3+strings[i,x])*3+b)
            cc.append(columns)
            vv.append(np.ones(len(columns)))
        rr += [cells+i*n+y,cells+np.arange(count*n)]
        cc += [columns,np.repeat(np.arange(count),n)]
        vv += [np.ones(len(columns)),-np.ones(count*n)]
        eq = sparse.coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),
                               shape=(cells+count*n,count+len(i))).tocsr()
        rhs = np.r_[target,np.zeros(count*n)]
        scale = np.r_[1/np.maximum(np.abs(target),1.e-9),np.ones(count*n)]
        sol = linprog(np.zeros(eq.shape[1]),A_eq=eq.multiply(scale[:,None]),b_eq=rhs*scale,
                      method="highs",options={"primal_feasibility_tolerance":1.e-9,
                                              "dual_feasibility_tolerance":1.e-9,
                                              "time_limit":100})
        if not sol.success:
            continue
        response = np.zeros((1+2*n,count))
        response[0] = sol.x[:count]
        for bit,outcome in enumerate((0,2)):
            mask = b == outcome
            response[1+2*y[mask]+bit,i[mask]] = sol.x[columns[mask]]
        pool.update(simplex_strings(strings,response.ravel(),n))
        try:
            return certify(sorted(pool),pairs,moments)
        except (AssertionError, StopIteration, ValueError, ZeroDivisionError):
            pass
    return None
