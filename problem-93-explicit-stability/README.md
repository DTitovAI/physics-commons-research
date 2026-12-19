# Explicit stability regions for the three-helper controlled-sign gate

Denis Titov · Independent researcher · OpenPhysics-Bench [Problem 93](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-cz-3photons)

The [proof](proof.md) excludes success probability above $2/27$ throughout a Frobenius neighborhood of radius $1/100$ of a continuous family of phase-normalized circuits. A separate sufficient test uses a six-port contraction within $1/50$ of its family, with no lower bound imposed on transmission to the selected detector. The two estimates also control deviations from the exact map. Distance is a matrix norm, not a probability. The result does not cover the entire search space.

The key is a scalar feedback construction that preserves contractivity. It controls both off-block directions by the six-mode defect. A weighted differential estimate, certified for every mixing angle, absorbs the error made by replacing the spectator calculation with the reduced map.

## Reproduction

Run from this directory, with Python 3.9 or later and assertions enabled.

~~~sh
python3 -I -B uniform.py
python3 -I -B slack.py
python3 -B controls.py
~~~

The first two commands verify the finite part of the argument with integer and rational arithmetic. The first reports positive matrices of sizes 1, 1, 80, 72, 72. Only the final matrix needs four subintervals. The third regenerates or checks both test inputs. An optional diagnostic with NumPy is available via `python3 -B diagnostics.py`. It checks direct permanent sums including repetitions, complex examples and negative controls in memory. The proof does not rely on numerical tests.

Using an authorized local copy of the task checker, run separately

~~~sh
python3 -I -B "$CHECKER" "$PWD/submission"
python3 -I -B "$CHECKER" "$PWD/example"
~~~

The [submission](submission/circuit.json) is a control with angle given by $(\cos t,\sin t)=(5/13,12/13)$. The [official local output](check_output.txt) is L2, score 30, at $2/27$. The [separate example](example/circuit.json) adds a rotation on two occupied helper ports. Its [local output](mixed_output.txt) is L1, score 28. Section 6 shows how it passes the six-port exclusion test outside the stated seven-port radius. The official checker certifies individual circuits only. Neither verdict verifies the stability theorem. No global Lean proof is submitted.

## Scope and attribution

The model and checker are from OpenPhysics-Bench Problem 93, accessed via its official task package. No gated task files are redistributed. The task sets a source cutoff of 2026-11-27.

This is a continuation of the same research that produced our [issue 4002](https://github.com/OpenRSI-Foundation/physics-commons/issues/4002) on 2026-12-19, after that cutoff. The family, normal-functional approach and earlier qualitative result were already known to us. The initial investigation also involved exposure to summaries of our own later work. This is not a blind run. The proof here derives the finite identities, norms and estimates directly from the model without calling the previous theorem or importing its computational files. We ask for separate review of both the mathematics and eligibility under the cutoff. We make no claim of independent rediscovery of the shared ingredients.

For comparison, issue 4002 gave a sufficiently small neighborhood with no specified radius. Here the radius is explicit for three helpers. The six-mode test and residual estimates are additional claims. Our [issue 433](https://github.com/OpenRSI-Foundation/physics-commons/issues/433) concerned near-bypass approximation and independent arms. Our [issue 990](https://github.com/OpenRSI-Foundation/physics-commons/issues/990) used singular values and gave a different unrestricted estimate. The posted scopes of [787](https://github.com/OpenRSI-Foundation/physics-commons/issues/787), [807](https://github.com/OpenRSI-Foundation/physics-commons/issues/807) and [1014](https://github.com/OpenRSI-Foundation/physics-commons/issues/1014) involve a monomial helper block or other unrestricted bounds. Those scopes are cited for comparison, with no later published bound used as a lemma. No external answer file was used. We do not claim an improved unrestricted upper bound or a definitive priority determination.

See the [work log](log.md) and [selected technical record](trace.jsonl). The latter includes early observations, changes in approach, verification sources and outputs with UTC timestamps. It is a selection, with machine-specific paths, restricted materials and parts of the exploratory work omitted.
