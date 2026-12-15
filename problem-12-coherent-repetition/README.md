# How far can two product signals go by repetition?

Denis Titov · Independent researcher · [Problem 12](https://openrsi.foundation/openrsi-physics/#task-bb84-capacity-threshold-v2)

**Written partial result.** Fix any two distinct product signals of equal length. Repeat each entire signal $n$ times. Use any density matrix on the two-dimensional span, allowing coherent superpositions and weights depending on $n$.

* The exact boundary for eventual positive coherent information by this construction is $(1-\sqrt{3/5})/2$ for BB84 and $(1-\beta)/4$ for two-Pauli, where $\beta^3+\beta^2+\beta=1$. Below each boundary a suitable fixed pair works for all sufficiently large $n$.
* From the boundary through the respective high-noise endpoints in the theorem, every fixed pair eventually gives **strictly negative** coherent information for every mixed logical state. A pure input gives zero. The result is uniform over the logical state.
* The proof also gives two explicit finite positive examples and an obstruction for larger classically labelled product codebooks.

The thresholds about 11.27017% and 11.40777% describe a design restriction. Known symmetric codes already reach higher noise. The full capacity thresholds, general entangled signals and arbitrary short-block designs remain outside the claim.

## How to check

1. [Theorems 1 and 2](proof.md) establish the positive direction and the classical-label estimates. [Root affinities](affinity.md) contains the one-letter calculation.
2. [Petz overlaps](petz.md) compares receiver and environment at the same arbitrary parameter. [Theorem 3](span.md) gives the uniform binary obstruction. The main review points are the exclusion of almost-pure logical inputs via (S2) and the estimate on small eigenvalues in (S3).
3. Run the following commands from this directory with Python 3.10 or newer, assertions enabled.

~~~text
python3 verify.py
python3 uniform.py
python3 identity.py
python3 stress.py
python3 replay.py
~~~

The first two commands use only the standard library, see [checks](checks.txt) and [uniform comparison](uniform.txt). The third uses SymPy for exact Pauli and polynomial expansions. The fourth uses NumPy for auxiliary randomized checks with a fixed seed. The final command checks the saved revisions. The inequalities in the manuscript supply the proof. The tests alone cannot establish it.

The project's numerical checker evaluates finite witnesses within a specified size limit. These are written theorems with no machine score or Lean certification claimed. The $10^{16}$ examples establish the sign analytically and do not improve the benchmark's positive-noise records. See [source scope](sources.md), [work log](log.md) and [technical record](actions.jsonl).
