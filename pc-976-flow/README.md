# Mean-curvature response of the Shi–Tam extension mass

Denis Titov · [Physics Commons PC-976](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976) · Partial result

A round surface has a special property. Once its exterior leaves are fixed to be Euclidean parallels, the ADM mass of the scalar-flat continuation is **exactly quadratic** in the prescribed boundary mean curvature. This round formula is due to Bo Chen. The converse here detects roundness on **one initial cut**. If just the cubic term vanishes for all small positive deficits from the Euclidean mean curvature, then the surface is round. The perturbations can all be realized by smooth nonnegative-scalar-curvature interiors. Accordingly, for every nonround strictly convex Euclidean surface there is a positive profile detecting failure of every exact quadratic formula in that variable.

## Reading order

1. [Matter law and normalization](proof.md). The starting surface is smooth, connected and strictly convex in Euclidean three-space. The physical mean curvature is positive and the slice is time-symmetric. Fixing the exterior leaf metrics and requiring conservation through scalar-flat shells with the ADM endpoint selects the continuation mass. Its differential has a positive adjoint weight.
2. [Single-surface rigidity theorem](rigidity.md). The cubic coefficient measures a defect of the Hessian operator. Two localized oscillations isolate the defect applied to a third, arbitrary smooth input. The moving measure matters in the concluding commutation identity.
3. [Second derivation](localization.md). Equation (18) gives the local high-frequency response of the exact Hessian about any smooth positive mean-curvature profile. Its derivative at the Euclidean data gives the same decisive identity.
4. [Spinorial test](spin.md). Neither normalized rule in #14319 obeys the extra shell postulate. Both give the correct slope at the specified weak limit. The signed pair, radius and determinant normalization can agree exactly for different continuation masses.
5. [Explicit examples and failure tests](audit.md). A support-function deformation gives a mixed Taylor coefficient $2c^2/375$. For the dipole example at deficit amplitude $1/10$, two exactly matched spectral inputs have continuation masses separated by at least $11R/72000$.

## Relation to earlier work

* [Shi and Tam, Theorem 2.1 and §2](https://arxiv.org/pdf/math/0301047) supply the scalar-flat parallel extension and its asymptotics. [Jauregui, Miao and Tam, §2](https://arxiv.org/pdf/1304.0721) study its limiting mass, continuous dependence and comparison. These constructions and the scalar-flat Brown–York monotonicity are prior results.
* [Bo Chen, #1809](https://github.com/OpenRSI-Foundation/physics-commons/issues/1809), [fixed proof](https://github.com/bochencs/pc0976-bartnik-spectral-flux-descent/blob/2fd68220c4fcc6f814b9ea3a2a70cc6ec5c3f1bc/PROOF.md), gives the exact round inverse, the round flux law, the restricted minimum and strict descent under broader leaf variations for nonconstant prescribed mean curvature. The new geometric direction is the converse at one surface. We do not claim a new round formula or a solution of the Bartnik minimization problem.
* [Wang and Yau, §5](https://arxiv.org/pdf/math/0602321) use backward parabolic weights in a hyperbolic reference problem. The adjoint here represents a derivative of the Euclidean extension mass.
* [#14319](https://github.com/OpenRSI-Foundation/physics-commons/issues/14319), [fixed calibration](https://github.com/DTitovAI/physics-commons-research/blob/3caecc2c9e2870efaba9a72e1d90725ada09e07c/pc-976-response/choice.md), supplies the two rules and their first-order test. Its precursor submissions are [#12352](https://github.com/OpenRSI-Foundation/physics-commons/issues/12352), [#13531](https://github.com/OpenRSI-Foundation/physics-commons/issues/13531), [#14187](https://github.com/OpenRSI-Foundation/physics-commons/issues/14187) and [#14293](https://github.com/OpenRSI-Foundation/physics-commons/issues/14293). The present comparison concerns the normalized versions and the additional second-order test.

## Limits

The ambient reference, the choice of slice and the allowed exterior evolution are specified here. The shell law is an additional calibration. Scalar-flat regions can carry gravitational curvature. No argument here selects this law for arbitrary vacuum regions. There is no proposed general observer selection, spacetime momentum assignment on dynamical cuts, strong-field extension through loss of convexity, or new null infinity theorem. The classification concerns the mass of this continuation only.

## Reproduction

The analytic arguments stand alone. No official checking program is specified. With Python 3.12, SymPy 1.13.3 and NumPy 2.3.5, run from this directory

~~~sh
python3 -B check.py
python3 -B frames.py
shasum -a 256 -c SHA256SUMS
~~~

[Constraint calculation](check.py) · [exact output](check.txt) · [spherical bound and matrix check](frames.py) · [output](frames.txt) · [research log](log.md) · [selected technical records](trace.jsonl) · [file hashes](SHA256SUMS). Floating-point diagonalization is illustrative only. The algebraic and numerical checks do not verify all infinite-dimensional estimates.
