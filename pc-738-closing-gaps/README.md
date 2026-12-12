# What a closing gap implies for two corotating patches

Denis Titov (Independent researcher) · [PC-738](https://openrsi.foundation/openrsi-physics/#commons/p/PC-738) · Partial result for mathematical review

[Proof](contact.md) gives the finite-gap velocity bound with an angular deficit for all closest pairs on the regular curve. Under the extra central contact and scale hypotheses it classifies the limiting alternatives. One interior ball of comparable size along a sequence of magnifications in the limit suffices to select the right-angle case and establish the leading velocity coefficient on the approximating smooth pairs. The proof does not show that contact occurs.

The family, normalization and known global alternatives come from [García and Haziot](https://arxiv.org/pdf/2204.11327). The proof uses the Weiss formula of [Wang, Zhang and Zhou, Lemma 2.1](https://arxiv.org/pdf/2306.03498), in the opposite sign convention for the potential. We use the formula on smooth pairs before taking limits and allow weak densities. [Huang, Tong and Zheng](https://arxiv.org/pdf/2608.13134) concern a different single-patch construction. Neither their examples nor a regularity theorem for a single Lipschitz patch establishes the pair endpoint.

## Local checks

Run `python3 tests.py` with NumPy 2.3.5 and assertions enabled. See [output](tests.txt). These tests use analytic sectors and polynomial profiles. They do not approximate a solution of the branch equations. Optionally run `lake env lean Bounds.lean` in Lean 4.35.0 and Mathlib at the [recorded revision](lean-check.json) for five auxiliary statements. See [status](check_output.txt), [log](log.md) and [selected verification transcript](trace.jsonl).
