# PC-4162 · A type Ib atom from periodic boundary conditions

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4162) · [Proof](proof.md) · Proposed full answer to the stated existence question

A connected three-dimensional model with independent Gaussian three-spin and four-spin couplings has a deterministic periodic subsequence selecting a single mixed Gibbs state for almost every realization. Its pure-state law is atomless. For every finite cluster, the overlap of two independent pure draws takes a single value almost surely. The single-spin overlap is zero while the diagonal exceeds $9/16$. The fully covariant metastate therefore has a dynamically frozen atom. Two neighboring sequences of periods instead select a pure state.

The mechanism is an exact family of spatially varying sign symmetries. There is no uniform spin-flip symmetry. The disorder has mean 5 and variance 1 on the active shapes. Negative bonds and local frustration occur at positive density. This answers an existence question allowing restricted shapes and nonzero means. The example does not settle the symmetric nearest-neighbor Edwards–Anderson problem or stability to adding random couplings on every shape. The term “dynamically frozen” uses the overlap definition in the question.

## Verification

From this folder run `python3 -I verify.py` and `python3 -I periods.py` with assertions enabled. Python 3.9+ standard library suffices. The first checks the numerical inequalities, finite repairs, two-replica swaps and periodic ranks by two methods. The second enumerates kernel fields directly at six periods. These are finite checks. The almost-sure limits and covariance require the written argument. There is no official checking program for this problem.

[Outputs](verification.txt) · [Log](log.md) · [Selected technical record](trace/README.md)

## Sources

- [N. Read, Structural analysis of Gibbs states and metastates in short-range classical spin glasses](https://arxiv.org/abs/2406.13071), especially the definitions, the examples involving slabs, the DF classification and the question on PDF p. 64.
- [B. Yoshida, Exotic topological order in fractal spin liquids](https://arxiv.org/abs/1302.6248) for background on polynomial representations and fractal symmetries.

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with literature search, model construction, proof, verification code and drafting. Independent mathematical review is requested.
