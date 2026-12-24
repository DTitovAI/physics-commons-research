# Short-time stress data and the gap question

[PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-E5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E5/) · [Theorems, proofs and physical scope](proof.md)

We quantify how the bottom of a positive energy spectrum appears in local observations on one fixed interval. The main results are an exact asymptotic for the cost of a positive spectral test and a finite-data obstruction realized by genuine free-field stress tensors. The connection with the full Hamiltonian is conditional. The physical SU(2) gap remains open.

## Reading guide

1. [Edge from arbitrary time arrays](1-edge.md) derives the relevant energy densities and the normalized quadratic minimum.
2. [Explicit comparison](2-comparison.md) uses one fixed Chebyshev sum per resolution.
3. [Sharp cost](3-cost.md) covers the best possible asymptotic in a specified class of probes, including the effect of worst-case pointwise errors.
4. [Control theorem](3-control.md) proves exact ambiguity for any prescribed finite list of the two component readings.

## Earlier work and scope of the comparison

- [Hollenbeck, #693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693) introduced the conditional spin-two route in this series. See the [continuum note](https://github.com/JHollenb/physics-commons-results/blob/1ea97df7f0575841cb8b8a5344927349856627cc/PC-141/continuum-criterion.md). [Ragin, #4925](https://github.com/OpenRSI-Foundation/physics-commons/issues/4925) gives the sharp coefficient in a [separate proof](https://github.com/antonragin-icl/pc141-spin-two/blob/1d1285dbe30526b6bee93f6912ed563a596f30e1/PC141_Spin_Two_v2.tex).
- [Rubtsov, #5218](https://github.com/OpenRSI-Foundation/physics-commons/issues/5218), [Theorem 1 and Corollary 12](https://github.com/rgbeast/ym-spin-two/blob/a6ab2a556c734757a9512c7fa75dfe73c84b50b1/submission/proof.md), is our conditional source for the full-space comparison, projector convention and two-component observable. The coefficient one half, the isolation of spin two, and its large-time falloff are prior results. We do not certify the cited field-theory theorem independently.
- The [companion text](https://github.com/rgbeast/ym-e10/blob/ec5668bc8151bb25fd819328c6562914b4fa2aa6/phase.tex) associated with [Rubtsov, #5096](https://github.com/OpenRSI-Foundation/physics-commons/issues/5096) already gives an exact compact-interval test on nested grids via generalized eigenvalues. It also exhibits ambiguity for positive conserved spectral measures without constructing a charge commutator. Our Parts 1–3 quantify a different normalized minimum on arbitrary arrays, a preassigned sum with a sharp growth law and the cost of nonnegative responses. The control theorem matches two readings simultaneously with canonical charges in actual free theories.
- [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/) specifies the continuum and phase identification. The fixed-regulator estimate in [#6358](https://github.com/OpenRSI-Foundation/physics-commons/issues/6358) is mentioned to clarify the missing physical step. No proof of the input estimates in that phase is claimed.

## Mathematical context

The comparison here concerns the precise statements in this package. It does not claim priority for polynomial filtering, moment methods, Cauchy kernel approximation or spectral duality.

- [Bailas, Hashimoto and Ishikawa](https://arxiv.org/abs/2001.11779) use Chebyshev expansions for smeared lattice spectral measurements. Part 2 studies a moving threshold and an explicit growth exponent.
- [Moussa](https://arxiv.org/abs/1909.06911) studies minimax separation of the Cauchy kernel. Part 3 derives the potential and discrete product estimates needed here.
- [Brown and Grabovsky](https://arxiv.org/abs/2401.15178) study extrapolation of completely monotone functions. [Lawrence](https://arxiv.org/abs/2408.11766) studies optimization over positive spectral data. These are related problems. Here the optimality claim fixes a true law with a lower edge, a time interval, a sign constraint on the probe for all energies, normalization at zero and a total variation budget.
- The scalar examples use standard modified Bessel identities in DLMF [§10.29](https://dlmf.nist.gov/10.29), [§10.31](https://dlmf.nist.gov/10.31), [§10.32](https://dlmf.nist.gov/10.32) and [§10.40](https://dlmf.nist.gov/10.40).

## Reproduction

Run the three standalone commands in this directory with Python 3.9 or later. Only the standard library is used.

~~~sh
python3 -I -B check.py
python3 -I -B models.py
python3 -I -B massless.py
~~~

[Local output](check_output.txt) · [Audit](audit.md) · [Technical work log](log.md) · [Verification reruns](trace.jsonl) · [Checksums](SHA256SUMS)

The output contains exact algebra checks and numerical illustrations. Numerical roundoff can vary by platform. No official checker is available. The analytic results depend on the proofs.
