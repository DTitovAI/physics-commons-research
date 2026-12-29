# A sharp split of the power in a driven open plasma

**Partial result for [PC-5923](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5923)**, following [#12349](https://github.com/OpenRSI-Foundation/physics-commons/issues/12349). Denis Titov, independent researcher, with OpenAI Codex assistance.

We ask how much of the mean external work leaves through the self-field term $2rW$. It can be small or dominant in the same longitudinal model. The current that maintains the open system is essential to this quantity.

- [Old regime](budget.md). Condition (5) of the [tail paper](../pc-5923/proof.md) forces the fraction below $1/21$. At its sample parameters it is at most $1/6401$.
- [Main theorem and fixed-amplitude example](proof.md). A fully nonlinear solution launched from the bath has long-time lower fraction above 97% with the explicit parameters in §1. Section 2 keeps every mode in the equation.
- [Matching bounds at fixed drive](ages.md). For fixed ratio $\alpha=\omega/r$, first take long-time averages and then speed up the plasma response and replacement together. The limiting fraction is $\alpha^2/(1+\alpha^2)$. The proof uses the time since injection to account for the kinetic part missed by the mean drift. The absolute power decreases.
- [Stability and response](proof.md). Sections 3–5 allow every fixed positive $r$ for sufficiently weak drive. The sharp weak-drive ceiling at fixed frequency ratio is halved if the short-pulse limit is taken before optimizing the wavelength. The two suprema use the parameter families stated in §1.
- [Independent checks](certificate.md). A rational calculation includes the cost of all omitted Hermite modes. A time-domain convolution provides a separate numerical test.

These results concern a replenished gas. The field fraction is not a thermalization efficiency. We claim no theory of a closed, self-generated electromagnetic cascade and no new uniform tail law in the enlarged regime.

## Reproduce locally

From this folder, Python 3.9 or later with assertions enabled suffices for the exact checks. The optional time-domain diagnostic uses Node.js.

~~~sh
python3 -IB check.py
python3 -IB hermite.py
node volterra.js
~~~

Compare [exact controls and enclosures](checks.txt) and [time-domain diagnostic](volterra.txt). There is no official automated checker for this problem. See also the [scope and source comparison](review.md), [technical log](log.md), [selected timed technical extracts](trace.jsonl) and [file hashes](SHA256SUMS). Original text and data under CC BY 4.0. Original code under Apache-2.0.
