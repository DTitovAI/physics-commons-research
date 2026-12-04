"""Exact D-wave threshold equations over Q(sqrt(6)) and decimal reconstruction."""
import argparse,json
from decimal import Decimal, localcontext
from pathlib import Path
import sympy as sp
from fit import channel,exponents

root=sp.sqrt(6)
K=sp.QQ.algebraic_field(root)
D=K.from_sympy(2*root/3)
v=(D-2)/(D+2)
v1=D/(2*(D+2)**2)
v2=D/(32*(D+2)**2)+D/(8*(D+2)**3)


def dd(j):
    return (v**j,j*v**(j-1)*v1,(j*v**(j-1)*v2+j*(j-1)*v**(j-2)*v1**2/2))


def components(t):
    rep=t.to_list()
    return tuple(sp.Rational(x.numerator,x.denominator) for x in ([0]*(2-len(rep))+rep)[::-1])


def exact_col(p):
    patterns=channel(p)
    xs=[]
    for i in (0,2):
        total=K.zero
        for (_,j,k),coeff in patterns[i].items():
            J,R=dd(j),dd(k)
            total+=coeff*(J[0]*R[2]-J[1]*R[1]+J[2]*R[0])*8/15
        xs+=list(components(total))
    return xs


def exact(model,out,d0,d2):
    rows=json.loads(model.read_text(),parse_float=Decimal)['terms']
    ps=exponents(4)
    assert all(tuple(row[:3]) in ps for row in rows)
    source={tuple(row[:3]):sp.Rational(str(row[3])) for row in rows}
    H=sp.Matrix.hstack(*(sp.Matrix(exact_col(t)) for t in ps))
    target=sp.Matrix([sp.Rational(d0),0,sp.Rational(d2),0])
    pivot=[ps.index(k) for k in ((0,0,1),(0,0,4),(0,1,3),(2,0,2))]
    coeff=sp.Matrix([sp.Rational(round(10**11*source.get(t,0)),10**11) for t in ps])
    delta=H[:,pivot].inv()*(target-H*coeff)
    for j,d in zip(pivot,delta):
        coeff[j]+=d
    assert H*coeff==target
    out.mkdir(parents=True,exist_ok=True)
    (out/'rational.json').write_text(json.dumps([[*t,str(w)] for t,w in zip(ps,coeff) if w])+'\n')
    with localcontext() as ctx:
        ctx.prec=80
        rows=['['+','.join(map(str,t))+','+format(Decimal(int(w.p))/Decimal(int(w.q)),'.18g')+']'
              for t,w in zip(ps,coeff) if w]
    (out/'amplitude.json').write_text('{"terms":['+','.join(rows)+']}\n')
    print('number of terms',len(rows),'maximum pivot adjustment',float(max(abs(d) for d in delta)))


def decimal_obstruction():
    A=sp.Matrix.hstack(*(sp.Matrix(exact_col(p)) for p in exponents(8)))
    HA=sp.diag(4000,60,100000,60)*A
    assert all(x.q==1 for x in HA)
    diffs=HA.row(0)-HA.row(2)
    assert all(int(x)%3==0 for x in diffs)
    assert (7-17)%3!=0
    print('modulo 3: all',len(diffs),'basis differences vanish; target residue',(7-17)%3)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('model',type=Path);ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--d0',default='.00175');ap.add_argument('--d2',default='.00017')
    a=ap.parse_args();decimal_obstruction();exact(a.model,a.out,a.d0,a.d2)
