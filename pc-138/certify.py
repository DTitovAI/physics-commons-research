"""Sharp reheating envelopes certified in Arb for a prescribed magnetic integral scale."""
import json
from fractions import Fraction
from flint import arb,ctx
ctx.prec=256
k0=10000
lo=arb(1)/10000
hi=arb(1)
scale=arb(744)/10**8
a=2*k0**2/(scale**2*1000000001**3)
b=2*k0**2/(scale**2*2000001**3)


def window(x):
    return (-a/x**2).exp()-(-b/x**2).exp()


def derivative(x):
    return 2*(a*(-a/x**2).exp()-b*(-b/x**2).exp())/x**3


def curvature_numerator(x):
    return a*(2*a-3*x**2)*(-a/x**2).exp()-b*(2*b-3*x**2)*(-b/x**2).exp()


def tangent_error(x):
    return (1-x)*derivative(x)+window(x)-window(hi)


def ar(q):
    return arb(q.numerator)/q.denominator


def bracket(func,l,r):
    left,right=Fraction(l),Fraction(r)
    positive_left=bool(func(ar(left))>0)
    assert (func(ar(left))<0 or positive_left) and bool(func(ar(right))<0)==positive_left
    assert func(ar(right))>0 or func(ar(right))<0
    for _ in range(120):
        mid=(left+right)/2
        value=func(ar(mid))
        assert value>0 or value<0
        if bool(value>0)==positive_left:
            left=mid
        else:
            right=mid
    return ar(left).union(ar(right))


def rounded(x,digits=14):
    factor=10**digits
    ll=(x.lower()*factor).floor().unique_fmpz()
    uu=(x.upper()*factor).ceil().unique_fmpz()
    def fmt(v):
        vv=int(v)
        return ('-' if vv<0 else '')+f'{abs(vv)//factor}.{abs(vv)%factor:0{digits}d}'
    return [fmt(ll),fmt(uu)]


def field_endpoint(heating):
    return arb(324)/100*(arb(771)/10000/heating).sqrt()


def run():
    peak=((b-a)/(b/a).log()).sqrt()
    assert lo<peak and peak<hi
    assert lo**2>2*a/3 and hi**2>2*b/3
    assert curvature_numerator(hi)>0
    inflection=bracket(curvature_numerator,'0.5','0.7')
    switch=bracket(tangent_error,'0.3','0.5')
    assert peak<switch and switch<inflection
    secant=(window(hi)-window(lo))/(hi-lo)
    assert derivative(hi)<secant and derivative(lo)>secant
    out={}
    for m in map(Fraction,('0.1','0.25','0.5','0.75','0.9')):
        x=ar(m)
        bottom=window(lo)+(x-lo)*secant
        if x<switch:
            top=window(x)
        else:
            assert x>switch
            top=window(switch)+(x-switch)*derivative(switch)
        out[str(m)]={'heating_kernel_min':rounded(bottom),'heating_kernel_max':rounded(top),
                     'safe_for_all_sup_ug':rounded(field_endpoint(top)),
                     'possible_for_some_sup_ug':rounded(field_endpoint(bottom))}
    return {'precision_bits':ctx.prec,'x_definition':'10000 per Mpc divided by k',
            'global_peak_k_per_mpc':rounded(k0/peak),
            'global_all_spectra_sup_ug':rounded(field_endpoint(window(peak))),
            'x_inflection':rounded(inflection),'x_switch':rounded(switch),
            'switch_mean_inverse_k_pc':rounded(switch*100),
            'upper_envelope_contact_line_k_per_mpc':rounded(k0/switch),
            'examples':out}


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
