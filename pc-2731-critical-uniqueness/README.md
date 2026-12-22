# Uniqueness at the critical cubic scale

[PC-2731](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2731) · Denis Titov · Independent researcher

**Partial result.** For small continuous periodic weak solutions with two genuinely nonlinear characteristic fields, uniform spatial Hölder exponent at least 1/3 forces uniqueness, including the critical exponent. With two independent smooth entropy Hessians and locally finite measure productions the sufficient exponent is 1/4, also inclusive. The statement covers two independent convex entropy inequalities. A single inequality does not meet this additional hypothesis.

* [Proof](proof.md) includes the common defect, the quartic cancellation, the signed transport lemma, the elimination of the defect at moving levels and the comparison up to the initial time.
* [Prior work and limitations](review.md) describes the overlap with the earlier all-entropy argument. [Work log](log.md) and [technical record](trace.jsonl) document the development.
* Run `python3 -IB check.py` in this folder to reproduce [the algebra checks](checks.txt). These tests do not verify the PDE proof. The catalog calls for expert verification.
