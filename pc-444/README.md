# The slowest current decay compatible with four optical measurements

The two-Drude reference has slow rate 1/5. With the same DC and optical values, a three-pole positive spectrum achieves 89/2020. Its late-time decay time is 404/89 times the reference value. The local participant checker reports L3. In the continuous model with at least 5% weight per pole the exact slow-rate infimum is the real root of 3125x³ − 700x² + 1455x − 63, approximately 0.04404888292064. With a maximum rate of 2 the minimum is attained at about 0.05937265031602. These are limits on identification from the prescribed optical data. [Proof and explicit quadrature](proof.md) · [Physics Commons PC-444](https://openrsi.foundation/openrsi-physics/#commons/p/PC-444)

## Reproduce

Run from this folder. The first command needs only Python 3 and its standard library. It reconstructs all three rational weights and both cubic bounds, brackets the roots, bounds the remaining optical weights, and compares all four observables exactly. The second command uses the project verifier and its records file from your authorized package.

~~~sh
python3 -B -I verify.py
python3 -I "$VERIFIER/check.py" submission
~~~

[Rational spectrum](submission/spectrum.json) · [Independent output](verification.json) · [Official program output](check_output.txt) · [Participant package at the tested revision](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/915e1d190a1902739601a79d43a715ecf02ad283/tasks/PC-000444)

The four data come from the registered reference based on Wang et al. The rate-measure inverse formulation has earlier work by Damböck and Grabovsky. The limits here concern the slowest component under a minimum weight condition. A material-independent microscopic relaxation bound is still open. [Wang et al.](https://arxiv.org/abs/2012.12800) · [Damböck's prior result](https://github.com/OpenRSI-Foundation/physics-commons/issues/121) · [Grabovsky](https://arxiv.org/abs/2101.02775)

Denis Titov, independent researcher. OpenAI Codex assisted with the mathematics, implementation and writing. [Dated log](log.md) · [Recorded checks](trace/verification.jsonl) · [Redacted tool events](trace/tools.jsonl)
