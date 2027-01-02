# Technical work log · 2027-01-02 UTC

[PC-2878 · Minimum action of the lifted retrograde orbit](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2878) · [Joung and van Koert, Theorems 1.2 and 3.6](https://arxiv.org/abs/2407.19159) · [Kandel, v2](https://arxiv.org/abs/2612.30195v2) · [Liu and Salomão](https://arxiv.org/abs/2612.32098)

I checked the cited scope in Joung and van Koert and the external inputs in Kandel v2. Initially I tried a single angle. It becomes singular near the retrograde orbit. This led to the torque estimate between two overlapping regions. The scalar estimate using the second derivative of the radial polynomial was needed because the contact density degenerates at the critical saddle in the limit.

Early interval tests were inconclusive near an unphysical corner and on the highest torque bins. The analytic radial cuts, weaker weights on the last bins and the virial correction give strict inequalities. I reproduced the complete subdivision with two compiler configurations, one using undefined-behavior instrumentation. The independent diagnostic checks the binding constants and compares derivatives before and after scaling. It does not prove any external input.

The [technical selection](trace.jsonl) contains UTC-stamped research notes and source comparisons made during the work, snapshots, recorded verification inputs, outputs and exit codes. This is a partial technical record. It omits personal data, some tool calls and intermediate calculations. Times identify recordings, not priority dates. Early notes and drafts can contain errors or superseded trials. Use the final files for verification. The catalog specifies expert review and lists no checking program for this problem.
