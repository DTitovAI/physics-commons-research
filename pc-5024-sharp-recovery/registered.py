"""Replay the whole interval with the project-supplied, unmodified slab checker."""
import argparse
import contextlib
from fractions import Fraction as F
from hashlib import sha256
import importlib.util
import io
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from pencil import Pencil

root=Path(__file__).resolve().parent
checker_hash="ea2a80ac5bd679b31d0fda81a17d1876b936e823b423a2817f9e41139e067859"
reference_hash="3cc32cd2a833159a54917256955f51b99238771a1450da290625366d6cd28331"
def check_all(checker_dir, emit):
    path=checker_dir/"check.py"
    assert sha256(path.read_bytes()).hexdigest()==checker_hash
    assert sha256((checker_dir/"records.json").read_bytes()).hexdigest()==reference_hash
    spec=importlib.util.spec_from_file_location("commons_slab_verifier",path)
    checker=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=checker
    spec.loader.exec_module(checker)
    seeds=json.loads((root/"wide-seeds.json").read_text())
    assert len(seeds)==42
    start=F(5163,1000)
    steps_per_anchor=64
    step=F(1,2000*steps_per_anchor)
    best=None
    scores=[]
    all_bytes=sha256()
    with TemporaryDirectory() as work:
        dest=Path(work)/"certificate.json"
        # Reproduce the exact score from the earlier accepted local checker run.
        dest.write_bytes((root/"previous-certificate.json").read_bytes())
        out=io.StringIO()
        with contextlib.redirect_stdout(out): checker.main([work])
        old=json.loads(out.getvalue())
        assert old["valid"] and old["score"]==204273
        for j,seed in enumerate(seeds):
            pencil=Pencil(seed)
            for k in range(steps_per_anchor):
                index=j*steps_per_anchor+k
                lo=start+index*step
                hi=lo+step
                cert,_=pencil.certificate(lo,hi)
                raw=(json.dumps(cert,separators=(",",":"))+"\n").encode()
                assert cert["permittivity_interval"]==[[lo.numerator,lo.denominator],[hi.numerator,hi.denominator]]
                dest.write_bytes(raw)
                out=io.StringIO()
                with contextlib.redirect_stdout(out): checker.main([work])
                verdict=json.loads(out.getvalue())
                if not (verdict["valid"] and verdict["milestone"]=="L3" and verdict["score"]>204273):
                    raise RuntimeError(f"Official verification failed at {index}: {verdict}")
                scores.append(verdict["score"])
                all_bytes.update(sha256(raw).digest())
                if best is None or verdict["score"]>best[0]:
                    best=(verdict["score"],index,raw,out.getvalue(),(lo,hi))
    assert start+len(scores)*step==F(648,125)
    main=root/"submission"/"certificate.json"
    if emit:
        main.parent.mkdir(exist_ok=True)
        main.write_bytes(best[2])
        (root/"check_output.txt").write_text(best[3])
    else:
        assert main.read_bytes()==best[2]
        assert (root/"check_output.txt").read_text()==best[3]
    return {"verifier_sha256":checker_hash,"records_sha256":reference_hash,
        "start":str(start),"end":str(start+len(scores)*step),"step":str(step),
        "certificates":len(scores),"uniform_minimum_ppm":min(scores),"maximum_ppm":best[0],
        "representative_index":best[1],"representative_interval":[str(i) for i in best[4]],
        "previous_score_ppm":old["score"],"ordered_certificate_hashes_sha256":all_bytes.hexdigest(),
        "representative_sha256":sha256(best[2]).hexdigest(),
        "minimum_per_block_ppm":[min(scores[i:i+steps_per_anchor]) for i in range(0,len(scores),steps_per_anchor)]}

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verifier_directory",type=Path)
    parser.add_argument("--emit-representative",action="store_true")
    args=parser.parse_args()
    print(json.dumps(check_all(args.verifier_directory,args.emit_representative),indent=2))
