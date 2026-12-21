# PC-1742 · A bounded additive gap at the isotropic steering threshold

Denis Titov · Independent researcher · Partial result

Writing $v_d$ for the all-POVM visibility, I obtain $d v_d\ge\log d-25$, hence the gap to the projective threshold is $O(1/d)$. The proof normalizes the outcome probabilities before correcting matrix errors on joint Gaussian exceedances. The bound is asymptotic in usefulness. The exact equality for every dimension remains open here.

* [Proof](submission/proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1742) · [Sources, attribution and internal review](review.md)
* [Local checks](check.py) · [Output](checks.txt) · [Official checker output](check_output.txt)
* [Development notes](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Run `python3 -I -B check.py` here with assertions enabled for the rational checks. The Python 3 standard library suffices. For the official comparator use `python3 -I /path/to/verifier/check.py submission` from this directory with the [PC-001742 verification package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks). It checks a Lean proof of the full equality. This submission contains a written partial bound and no Solution.lean. OpenAI Codex assisted with development, checking and writing. Please assess the mathematics independently.
