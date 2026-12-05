"""Interval arithmetic for the symmetric six-state threshold and explicit finite encoders."""
from fractions import Fraction
from flint import arb, ctx, fmpq
from math import factorial
import argparse
import json


def exact(x):
    r=Fraction(x)
    return arb(fmpq(r.numerator,r.denominator))


def quartic(q):
    return (((16*q+32)*q-84)*q+45)*q-5


def root_bracket():
    left=Fraction('0.15108129501078695')
    right=Fraction('0.15108129501078696')
    if not quartic(left)<0<quartic(right) or not (0<left<right<Fraction(1,6)):
        raise ArithmeticError('failed rational root isolation')
    return ['0.15108129501078695','0.15108129501078696']


def affinities(q,mu,v):
    a=(1-2*q)/(1-q)
    C=q*(2-3*q)/(1-q)
    D=1/q
    w=D*v/(D+v)
    nq=(1+C*w)/(2*C)*(1+(1-a*a/(1+C*w)).sqrt())
    inv_ne=1/(v+D)+(D/(v+D))**2/nq
    cb=(-mu*mu/(2*(v+1/(1-2*q)**2))).exp()
    ce=(-mu*mu*inv_ne/2).exp()
    return cb,ce


def direct_repetition(qtext):
    q=exact(qtext)
    a=1-2*q
    b=(q*(2-3*q)).sqrt()/(1-q)
    found=None
    for j in range(1,201):
        t=exact(Fraction(j,1000))
        root=(1-t*t).sqrt()
        cb=((1-a*a*t*t).sqrt()).upper()
        ce=(q*root + (1-q)*(1-b*b*t*t/(1+b*root))).lower()
        if ce<=cb:continue
        for logn in range(1,80):
            n=1<<logn
            pref=64*arb(1).exp()/9*(1+4*(n*(1/ce-1)).sqrt())
            logratio=n*(ce/cb).log()+arb(2).log()-pref.log()-(1+arb(2).log()-n*cb.log()).log()
            if logratio>0:
                if found is None or logn<found['log2_repetition_length']:
                    found={'symmetric_error':qtext,'input_sign_mean':str(Fraction(j,1000)),
                           'trusted_flip_probability':str((1-Fraction(j,1000))/2),
                           'log2_repetition_length':logn,'strict_margin':(ce-cb).lower().str(18),
                           'log_entropy_ratio_lower':logratio.lower().str(16)}
                break
    if not found:raise ArithmeticError('no finite repetition certificate')
    return found


def spin_error(qphase,T,inverse_k):
    a=1-2*qphase
    b=2*(qphase*(1-qphase)).sqrt()
    geom=qphase/(1-qphase)
    n0=qphase/a
    L=b*T/(2*a)
    A=b*T/(2*a.sqrt())
    H=[2**(2*j-1)*(factorial(j)*n0**j+A**(2*j)) for j in (1,2,3)]
    R1=(1+H[0]).sqrt()
    R3=(1+7*H[0]+6*H[1]+H[2]).sqrt()
    inverse_root=inverse_k.sqrt()
    spectrum=b**2*T**2/(4*a)*(2/(qphase*(1-qphase))).sqrt()*inverse_root
    angle=b**3*T**3/(3*a**3)*inverse_root
    cutoff=2*geom/(1-geom)/(1-b)*inverse_k
    rotation=4*L/a.sqrt()*(2*(qphase*(1-qphase)).sqrt()/(1-geom)*R1*inverse_root+R3*inverse_k)
    return spectrum+angle+cutoff+rotation


def finite(qtext,mutext,vtext):
    q,mu,v=map(exact,(qtext,mutext,vtext))
    if not 0<q<exact(Fraction(1,6)) or not mu>0 or not v>0:
        raise ValueError('invalid six-state parameters')
    cb,ce=affinities(q,mu,v)
    margin=(ce-cb).lower()
    if not margin>0:raise ValueError('no limiting affinity margin')
    T=1
    while True:
        cut=2*(-(T-mu)**2/(2*v)).exp()
        if T>mu and 2*(2*cut).sqrt()<margin/32:break
        T*=2
    ab=1-2*q
    variance=1+ab*ab*v
    R=1
    while True:
        tails=2*(-(R-ab*mu)**2/(2*variance)).exp()
        if R>ab*mu and tails<margin/32:break
        R*=2
    bins=2
    while True:
        inflate=(ab*mu*exact(Fraction(2*R,bins))/variance).exp()
        if cb*(inflate-1)<margin/32:break
        bins*=2
    a0=(1-2*q)/(1-q)
    b0=(1-a0*a0).sqrt()
    power=32
    while power<=2**32:
        inv=arb(2)**(-power)
        quarter=inv.sqrt().sqrt()
        inv_k1=2*inv/q
        inv_k0=2*inv/(1-q)
        # Central normal-to-lattice reverse-channel estimate for the revealed-sign group.
        fifth=inv_k1.root(5)
        classical=8*T*inv_k1.root(10)**3+10*fifth+12*inv_k1.sqrt()+2*T*T*inv_k1+(2*T*fifth).expm1()
        off_count=(T/q.sqrt()+b0*T/(a0*(1-q)).sqrt())*quarter
        rare=2*q*(1-q)*inv.sqrt()
        eve_error=rare+off_count+classical+spin_error(q/(2*(1-q)),T,inv_k0)+2*cut+2*inv.sqrt()
        elow=(ce-2*eve_error.sqrt()).lower()
        dbin=2*(bins+2)*(2*inv.sqrt()+ab**2*T*T*inv)+2*cut+2*inv.sqrt()
        bhigh=(cb*inflate+tails+2*dbin.sqrt()).upper()
        if quarter<q/2 and T*inv.sqrt()<exact(Fraction(1,2)) and elow>bhigh and bhigh<1:break
        power+=8
    else:raise ArithmeticError('explicit length search exceeded the configured limit')
    outer=1
    while outer<10000:
        n=1<<outer
        pref=64*arb(1).exp()/9*(1+4*(n*(1/elow-1)).sqrt())
        logratio=n*(elow/bhigh).log()+arb(2).log()-pref.log()-(1+arb(2).log()-n*bhigh.log()).log()
        if logratio>0:break
        outer+=1
    else:raise ArithmeticError('outer length limit')
    return {'symmetric_error':qtext,'mean':mutext,'variance':vtext,'latent_cutoff':T,'observation_cutoff':R,
            'number_of_interior_bins':str(bins),'log2_inner_length':power,'log2_outer_length':outer,
            'latent_grid_step':'1/m',
            'dyadic_probability_bits':3*power//2+(4*T+2).bit_length(),
            'gaussian_affinity_margin':margin.str(18),'finite_eve_affinity_lower':elow.str(18),
            'finite_bob_affinity_upper':bhigh.str(18),'log_entropy_ratio_lower':logratio.lower().str(16)}


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--case',nargs=3,metavar=('Q','MEAN','VARIANCE'))
    a=ap.parse_args()
    ctx.prec=256
    cases=[a.case] if a.case else [('0.15','2','5'),('0.151','14','200'),('0.15108','100','10000')]
    print(json.dumps({'quartic_root_bracket':root_bracket(),'single_repetition':[direct_repetition(q) for q in ('0.147','0.148','0.1483','0.14833')],'finite_protocols':[finite(*c) for c in cases]},indent=2))
