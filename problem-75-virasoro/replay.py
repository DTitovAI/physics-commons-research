"""Run the original checker's replay function at an explicit charge and spectral gap."""
import argparse
from fractions import Fraction
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path

OFFICIAL_SHA256 = '6c58131874b65506a9eef9730133c4bdc9be32ddf92812949a641de403addc83'

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('verifier',type=Path)
    parser.add_argument('submission',type=Path)
    parser.add_argument('charge',type=Fraction)
    parser.add_argument('gap',type=Fraction)
    args = parser.parse_args()
    if sha256(args.verifier.read_bytes()).hexdigest() != OFFICIAL_SHA256:
        parser.error("this replay is pinned to the verifier revision specified in the README")
    spec = spec_from_file_location('external_virasoro_verifier',args.verifier)
    verifier = module_from_spec(spec)
    spec.loader.exec_module(verifier)
    data = verifier.read_submission(args.submission)
    score, message = verifier.replay(data,charge=args.charge,gap=args.gap)
    if score != 100:
        raise ValueError(message)
    print(json.dumps({'replay_score':score,'charge':str(args.charge),'gap':str(args.gap),'message':message}))
