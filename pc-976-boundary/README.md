# Quasi-local four-momentum across vanishing null expansions

**Proposed full solution of the [PC-976 construction question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976)** · Denis Titov · Independent researcher

## Which prescription is the proposed answer?

Use [formula (5), §§1–7](proof.md) for every surface, with the prescribed normal observer and full second fundamental forms. The [single-formula check](scope.md) follows this choice through the sign, flat, strong-field and four-vector tests. This is a proposal for expert review. **Zero mass can occur with a curved interior.** Neither a rigidity result nor universal physical preference is claimed.

## Domain and result

Fix the orientation, outside, future direction, induced spin structure, normal frame and spatial axes as specified in §§1 and 5. Use a smooth closed spacelike boundary of a smooth compact connected spacelike spin region. Positivity uses the dominant energy constraint. The calculation uses only surface and frame data. With the full normal connection and second forms, no sign condition on either null expansion is needed.

The [previous construction, #12352](https://github.com/OpenRSI-Foundation/physics-commons/issues/12352), divides by the inward convergence $B$. On strictly dominant paths approaching the same unit equator its limiting mass can take every value in $[0,1/2]$. Consequently a continuous construction through that surface must change some values on the earlier domain.

Here a relative index selects two signed levels. Bound each from above by its corresponding tangential spin-derivative test (5). The resulting matrix is positive semidefinite under the stated energy constraint and zero on the boundary of every compact spacelike Minkowski region with the ambient spin structure. The mass at the unit equator is 1. The evolving torus includes a failure of the usual holomorphic frame equations. Both four-vectors at infinity are recovered on the large spheres with the falloffs and alignments in §6.

## Other choices and limitations

The [earlier presentation](https://github.com/DTitovAI/physics-commons-research/blob/bea466218e185c343cc0a59887464408464c3b36/pc-976-boundary/README.md) emphasized the signed levels with a trace-based observer reduction. Its flat guarantee uses achronality. [Selection, §3](selection.md) studies a separate singular-value bound. Neither is used to pass any of the checks for (5). The fixed-observer formula requires more surface data and can give different masses for different normal observers. See [calibration](calibration.md) for dependence at infinity.

Spherical agreement with Misner–Sharp from #12352 is lost in general. Monotonicity and priority over the whole family of Bergqvist (1992) remain open.

## How to check the argument

| Question | Location |
|---|---|
| Why are the two levels nonnegative? Where do flat zero modes lie? | [Index, complementary cut and flat domains, §§2–5](proof.md) |
| Are momentum as well as energy recovered? Do the holomorphic equations actually fail? | [ADM and Bondi–Sachs limits, hemisphere and solid torus, §§6–7](proof.md) |
| What changed from the earlier construction? | [Schur comparison (C1)–(C2) and discontinuity (C3)](comparison.md) |
| What distinguishes the earlier spectral mass from a normalized spin frame? | [Sharp leading gap on a strictly convex example](spinors.md) and [prior work](background.md) |
| Which changes of normal preserve a timelike limit? | [Bounded boosts and a sharp Gram determinant estimate](calibration.md) |
| Can two viable choices give different finite masses? | [Observer minimization](observers.md) and [radiative and toroidal examples](examples.md) |
| What selects the trace rule in this class? | [Exact cylinders](cylinder.md) and [selection and its limits](selection.md) |

For the separate signed rule, the additional physical test changes only the axial identification length on a fixed lifted vacuum cylinder with periodic axial spinors. Period independence of the mass per proper axial length, combined with recovery on the specified radiative Bondi cuts, forces a zero shear coefficient for positive traces in the continuous four-scalar family of (O2). The remaining terms of (O2) are fixed in this comparison. This does not select an extension on the trapped sector or prove uniqueness for arbitrary functionals. The cylindrical energy conversion is given explicitly in [§1](cylinder.md).

## Reproduction and provenance

[Sources and previous submissions](background.md) · [Internal checks and limitations](review.md) · [Technical log](log.md) · [Selected dated evidence](trace.jsonl) · [File digests](SHA256SUMS)

PC-976 calls for expert review. Four internal programs use the Python 3 standard library. Run from this directory with assertions enabled. The last digits of illustrative floating-point checks may depend on the platform.

~~~sh
python3 -IB check.py
python3 -IB observer_check.py
python3 -IB pencil.py
python3 -IB verify.py
python3 -IB cap_check.py
shasum -a 256 -c SHA256SUMS
~~~

Compare [index and geometry](check_output.txt), [observer calculations](observer_output.txt), [finite pencil](pencil.txt) and [gap and cylinder computations](checked.txt). The programs check identities and examples. The estimates on arbitrary sections, stability of the index and limiting arguments require the proofs.

The analysis and drafting used OpenAI Codex. The evidence file is a selection of dated technical artifacts and checks. Text and data are offered under CC BY 4.0 and code under Apache-2.0.

[Additional controls for (5) and (6)](cap_check.py) · [Output](cap_output.txt) · [Verification details](scope.md)
