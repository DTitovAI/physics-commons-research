# Quasi-local four-momentum across vanishing null expansions

**Partial result for [PC-976](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976)** · Denis Titov · Independent researcher

## Result

The [previous construction, #12352](https://github.com/OpenRSI-Foundation/physics-commons/issues/12352), eliminates one spinor component by dividing by the inward convergence $B$. On smooth paths of strictly dominant data approaching the same unit equator, its limiting mass can take every value in $[0,1/2]$. Consequently any continuous construction through that surface has to change some values on the earlier domain.

We retain both components. A relative boundary index locates two levels in the signed spectrum of the integrated Nester–Witten form. This gives a positive semidefinite energy–momentum matrix under the dominant energy constraint on a compact spacelike spin filling, including surfaces on which both expansions change sign. The signed mass at that equator is 1. An evolving torus illustrates an open set on which the usual holomorphic equations admit no spin frame. The proofs give both four-vector limits in specified asymptotic frames.

## Which observable to evaluate

1. Fix orientation, outside, future direction and the induced spin structure on the closed boundary. Use a smooth normal pair to record its data. For the **primary rule** reduce the traces and normal connection as in [selection, §2](selection.md). In ordinary cases this amounts to minimizing (O2) with the shear coefficient set to zero. If a trace vanishes identically on a component, use the continuous limiting data there.
2. Use the reduced traces and connection in (1) of [the main text](proof.md). Count levels by (3)–(4) with the total area radius, and use the signed levels in §5. The initial normal pair drops out of the scalar readings. For spatial components specify axes or the indicated polar alignment. This construction vanishes on compact achronal Minkowski domains. Stronger rigidity on limiting observer strata is open.
3. For **unrestricted Minkowski fillings**, [selection, §3](selection.md) defines a separate upper bound by singular values for use on all surfaces. It can vanish even for a curved filling. The residual test (5) in the main text is a different option for a fixed observer or [full tensor reduction](observers.md). It needs both second forms and cannot be evaluated from the three reduced fields alone. Each option is defined uniformly, without first testing the interior for flatness.

The reference split is intrinsic to the spin surface. A choice of spatial axes, a restriction on the flat test or a loss of rigidity, and the hypotheses at infinity remain material. Spherical agreement with Misner–Sharp from #12352 is lost in general. No universal physical preference, general monotonicity or priority over every prescription in Bergqvist (1992) is claimed.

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

The additional physical test changes only the axial identification length on a fixed lifted vacuum cylinder with periodic axial spinors. Period independence of the mass per proper axial length, combined with recovery on the specified radiative Bondi cuts, forces a zero shear coefficient for positive traces in the continuous four-scalar family of (O2). The remaining terms of (O2) are fixed in this comparison. This does not select an extension on the trapped sector or prove uniqueness for arbitrary functionals. The cylindrical energy conversion is given explicitly in [§1](cylinder.md).

## Reproduction and provenance

[Sources and previous submissions](background.md) · [Internal checks and limitations](review.md) · [Technical log](log.md) · [Selected dated evidence](trace.jsonl) · [File digests](SHA256SUMS)

PC-976 calls for expert review. Four internal programs use the Python 3 standard library. Run from this directory with assertions enabled. The last digits of illustrative floating-point checks may depend on the platform.

~~~sh
python3 -IB check.py
python3 -IB observer_check.py
python3 -IB pencil.py
python3 -IB verify.py
shasum -a 256 -c SHA256SUMS
~~~

Compare [index and geometry](check_output.txt), [observer calculations](observer_output.txt), [finite pencil](pencil.txt) and [gap and cylinder computations](checked.txt). The programs check identities and examples. The estimates on arbitrary sections, stability of the index and limiting arguments require the proofs.

The analysis and drafting used OpenAI Codex. The evidence file is a selection of dated technical artifacts and checks. Text and data are offered under CC BY 4.0 and code under Apache-2.0.
