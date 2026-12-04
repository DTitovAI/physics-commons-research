"""Replay the continuum inequalities for the rational center and rectangle vertices.

This supplementary rational-domain certificate uses the public problem's
unchanged interval-math routines. The separate decimal center is submitted to
the official checker through its normal input path.
"""
import argparse,importlib.util,json
from fractions import Fraction
from pathlib import Path
from flint import arb,ctx
from exact_threshold import K,components,dd,exact_col
from fit import channel
from sympy import Rational,Matrix

ctx.prec=160


def realball(x):
    a,b=components(x)
    return arb(int(a.p))/int(a.q)+arb(6).sqrt()*int(b.p)/int(b.q)


def extra_thresholds(co):
    a0=K.zero;a1=K.zero;a2=K.zero
    for p,val in co:
        scale=K.from_sympy(Rational(val.numerator,val.denominator))
        for I,chan in enumerate(channel(p)):
            for (_,j,k),w in chan.items():
                j0,j1,_=dd(j);k0,k1,_=dd(k)
                if I==0:a0+=scale*w*j0*k0
                if I==2:a2+=scale*w*j0*k0
                if I==1:a1+=scale*w*(j1*k0-j0*k1)*2/3
    out=list(map(realball,(a0,a2,a1)))
    for a,b in zip(out,['.217','-.0444','.0379']):
        assert abs(a-arb(b))<arb('.000001')
    return list(map(str,out))


def check(path):
    s=importlib.util.spec_from_file_location('interval_pion',path)
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
    limits=m.read_json(path.with_name('records.json'))['thresholds']
    base=Path(__file__).resolve().parent
    out={}
    coords={'center':('.00175','.00017'),'0':('.00145','.00011'),
            '1':('.00145','.00023'),'2':('.00205','.00011'),'3':('.00205','.00023')}
    for loc,(d0,d2) in coords.items():
        data=json.loads((base/'family'/loc/'rational.json').read_text())
        co=[(tuple(t[:3]),Fraction(t[3])) for t in data]
        H=Matrix.hstack(*(Matrix(exact_col(p)) for p,w in co))
        assert H*Matrix([Rational(w.numerator,w.denominator) for p,w in co])==Matrix([Rational(d0),0,Rational(d2),0])
        amplitude=m.PionAmplitude(co)
        amplitude.check_roots(limits);amplitude.check_threshold(limits);amplitude.check_cut(limits)
        out[loc]={'D0':d0,'D2':d2,'S0_S2_P1':extra_thresholds(co),'continuous_checks':True}
        print('passed',loc,d0,d2,flush=True)
    (base/'family-verdict.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('official_checker',type=Path)
    check(p.parse_args().official_checker)
