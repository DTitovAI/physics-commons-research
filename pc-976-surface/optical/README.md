> **Auxiliary construction, prior stage.** The statements about a partial result and an unresolved interface below describe the unregularized rule (4). Use [the combined definition](../proof.md) for the final result. The manifest at the top level covers this historical note and the final result.

# PC-976 · One optically fixed observer for spectral energy-momentum

Denis Titov · Partial result for [PC-976](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976) · [Written task](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/main/tasks/PC-000976/instruction.md)

**Question.** Can one evaluate one spectral energy-momentum using a normal selected from the surface itself, including in dynamical strong fields? What breaks when a whole null second form disappears?

**Answer on a regular domain.** Use the co-closed normal connection with the mean ingoing optical square fixed at its flat spherical scale. This is smooth wherever the ingoing tensor is nonzero somewhere, even if its trace vanishes everywhere. Use this observer in (4) of [the main proof](proof.md). With the stated orientation and filling hypotheses this gives a future causal or zero four-vector under DEC, zero for a Minkowski filling, and the nonnegative spherical Misner-Sharp calibration. The full ADM and Bondi-Sachs limits hold under the falloff in [the transfer theorem](limits.md). The estimate allows an arbitrarily large constant normal boost on each cut. A shear-dependent change of scale that would affect the uncorrected answer cancels. The reference axes and the ambiguity of a physical frame at a stabilizer are specified explicitly.

**A sharp warning.** A smooth spacetime satisfying strict DEC has a timelike tube along which the regular branch fails to join its spherically calibrated value. See [the obstruction, §§2-4](interface.md). In a dipole perturbation of a pure shear, the available gain increases with coefficient $1/81$. Continuity under the smaller-channel bound needs at least $1/72$. The resulting $1/648$ is a deficit in an upper bound. This obstruction goes beyond the particular choice of constant for a class of co-closed observers. It is one reason for the partial claim. The written question does not separately impose a global continuity axiom. We leave open a satisfactory prescription across this change of type.

## Reading order

1. [Observer and maximality of its continuous domain](observer.md). The surface chooses a finite observer except for the unobservable constant when both null forms vanish identically.
2. [One formula, sign, flatness and calibration](proof.md). There is one rule for both labelled channels, with a constraint preventing an artificial splitting of coincident channels. The scale and the response follow from explicit additional postulates.
3. [Uniform comparison and both asymptotic four-vectors](limits.md). The inverse weight can grow arbitrarily large. Only a compression on two modes needs a lower bound.
4. [Dynamical examples](tests.md). A nonspherical crossing, pure shear and a finite-shear limit test. Also a failure of a converse flatness statement.
5. [An actual jump and a class obstruction](interface.md). The smooth spacetime in §4 gives a direct test of the boundary of applicability.
6. [Second variation](variation.md). Even diverging constant rapidities with a small angular remainder cannot restore the extra scalar-flat exterior continuation law on the indicated profiles.
7. [Sources and comparison](sources.md) · [Adversarial checks and reproduction](audit.md) · [Work log](log.md) · [Selected technical record](trace.jsonl).

## Reproduction

There is no official checking program for this task. From this folder use Python 3 with NumPy for the last two programs. The algebraic test uses the standard library.

~~~sh
python3 -IB checks.py
python3 -IB sphere.py
python3 -IB direct.py
(cd .. && shasum -a 256 -c SHA256SUMS)
~~~

The saved outputs are [checks.txt](checks.txt), [sphere.txt](sphere.txt) and [direct.txt](direct.txt). Floating-point output can vary in the last digits. These are internal diagnostics. The estimates are analytic. No external validation or physical uniqueness is claimed.

Text and data are offered under CC BY 4.0 and code under Apache-2.0. These licenses apply to this contribution and do not relicense referenced works.
