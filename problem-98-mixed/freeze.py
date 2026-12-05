"""Freeze an independently optimized cell at one rational coupling."""
import argparse
import json
from fractions import Fraction
from math import lcm
from pathlib import Path

from certificate import quantize


def freeze(record, coupling):
    coeffs=quantize(record,coupling,grid=100000000)
    denominator=lcm(*(x.denominator for x in coeffs))
    data={key:record[key] for key in ('points','extra','operators')}
    data['rational_certificate']={
        'g':str(coupling),
        'denominator':denominator,
        'numerators':[int(x*denominator) for x in coeffs]
    }
    assert quantize(data,coupling)==coeffs
    return data


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('search_record',type=Path)
    p.add_argument('coupling',type=Fraction)
    p.add_argument('output',type=Path)
    args=p.parse_args()
    record=json.loads(args.search_record.read_text())
    args.output.write_text(json.dumps(freeze(record,args.coupling),indent=1)+'\n')
