"""Build the exact integer certificate from the two original Laguerre vectors."""
import argparse
from functools import reduce
import json
from math import factorial, gcd
from pathlib import Path


def make_bound(item, decimal_denominator):
    order = item['order']
    indices = [(m,d-m) for d in range(1,order+1,2) for m in range(d+1)]
    numerators = item['laguerre_numerators']
    if len(indices) != len(numerators):
        raise ValueError("incorrect number of Laguerre coefficients")
    # 2^m m! 2^n n! divides 2^order order! for every retained pair.
    common = 2**order * factorial(order)
    denominator = decimal_denominator * common
    terms = [[m,n,z*(common//(2**(m+n) * factorial(m) * factorial(n)))]
             for (m,n),z in zip(indices,numerators) if z]
    divisor = reduce(gcd, (row[-1] for row in terms), denominator)
    weight = item['weight']
    return {'functional':{'denominator':denominator//divisor,
                          'terms':[[m,n,z//divisor] for m,n,z in terms]},
            'weights':[[0,weight],[1,weight],[2,-weight]],
            'rhs':item['integer_rhs'], 'tail':{'from':item['spin_tail'],'method':'spin'}}


def build(data):
    windows = [{'spin':1,'range':['1',data['window_end']]},
               {'spin':1,'chiral':True},{'spin':2,'chiral':True}]
    bounds = [make_bound(item,data['decimal_denominator']) for item in data['functionals']]
    if [bound['rhs'] for bound in bounds] != [4,-3]:
        raise ValueError("expected the lower and upper integer bounds in that order")
    return {'format':'virasoro-gap-v1','scope':'all-signed-spins-and-chiral','windows':windows,
            'bounds':bounds,'proof':{'contradiction':{'bounds':[[0,1],[1,1]]}}}


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('coefficients',type=Path)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    certificate = build(json.loads(args.coefficients.read_text()))
    args.output.write_text(json.dumps(certificate,separators=(',',':'))+'\n')
