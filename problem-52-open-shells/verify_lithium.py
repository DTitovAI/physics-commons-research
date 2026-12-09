"""A conditional bridge for lithium. No four-electron beryllium input is certified here."""
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json
from helium import terms, trial_lower
from gaussians import upper

F = Fraction

def sqrt_upper(x):
    scale = 10**20
    k = isqrt(x.numerator*scale**2//x.denominator)
    assert F(k,scale)**2 <= x < F(k+1,scale)**2
    return F(k+1,scale)

def four_electron_lower():
    from verify_anchor import from_hydrogenic_block, check
    from double_virtual import pair_sources
    tau = F(13,8)
    lower = -F(116149,40000)
    e4 = -F(15489,2000)
    a = 1
    q = a+tau
    configs = ((2,2),(2,3),(3,3))
    # The first omitted full-core configuration is (2,4). With a core hole
    # even the largest free sigma is only 1/2 + 3/8.
    assert lower/tau-a*(1+F(1,8)+F(1,32))-e4/q > 0
    t,r = 8,4
    params = dict(rates=["1/2","3/2","4"],count=2,lmax=3)
    blocks = [from_hydrogenic_block(configs,t,r,par,2-tau) for par in (0,1)]
    pairs = [pair_sources(row[0],r,params) for row in blocks]
    check(3,tau,e4,t,r,blocks,pairs,2,lower)
    return e4

def main():
    trial = json.loads(Path(__file__).with_name("lithium.json").read_text())
    keys = terms(trial["degree"])
    assert len(keys) == len(trial["helium"])
    p = {k:F(c,trial["den"]) for k,c in zip(keys,trial["helium"])}
    e2 = -9+3*trial_lower(3,p)
    e3 = upper(3,trial["trial"])
    needed = 2*e3-e2
    assert needed < F(-7668678,10**6)
    abs_he = F(116149,40000)
    for abs_be in (F(147,10),F(2997,200)):
        abs_li = ((sqrt_upper(abs_he)+sqrt_upper(abs_be))/2)**2
        margin = -abs_li-needed
        if abs_be == F(147,10):
            assert margin > 0
        else:
            assert margin < 0
        print(f"If E4(4) >= {-abs_be}, the certified curvature lower bound "
              f"is {margin.numerator*10**8//margin.denominator}/10^8 hartree.")
    e4 = four_electron_lower()
    margin = e4-needed
    assert margin > F(-75822,10**6) and margin < 0
    print("Direct unrestricted estimate E4(3) >= -7.7445, D3(3) > -0.075822 hartree.")
    print("It suffices to prove E4(3) >= -7.668678 hartree.")
if __name__ == "__main__":
    main()
