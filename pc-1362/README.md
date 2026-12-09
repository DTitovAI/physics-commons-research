# A unique energy crossover from continuous-edge cancellation in an interacting chain

Three thermal preparations of the same decorated Ising chain cool in the same reversible bath. The hottest preparation starts with the greatest excess energy, then crosses the warm preparation exactly once. The full microscopic energy crosses between 10.08464 and 10.08465 units of site update time. The mean visible bond correlation crosses earlier, between 5.40321 and 5.40322. Both observables have a leading long-time exponential rate of 16/13. The algebraic power changes from 3/2 to 5/2 for the hottest preparation, giving it an extra factor of 1/t. An intermediate preparation instead changes the amplitude while retaining power 3/2. [Proof, construction and sources](proof.md)

The volume limit is taken first. Spins and auxiliary variables interact through one finite-state, temperature-independent nearest-neighbour Hamiltonian. The calculation derives the signed spectral density seen by the bulk observable from the local update rule. For full energy there is an extra atom at rate 2. Both kinds of acceleration therefore occur in a single model. The research result concerns a one-dimensional example of the general question on the site. The separate Lean milestone concerns the two-dimensional antiferromagnet studied by Pomares and coauthors. [PC-1362](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1362) · [Pomares et al.](https://arxiv.org/abs/2603.11326)

Run these commands from this directory with standard Python 3 and assertions enabled.

~~~sh
python3 -I -B verify.py
python3 -I -B crosscheck.py
~~~

The first command uses outward-rounded dyadic and rational arithmetic to certify the energy coefficients, crossing signs and time brackets. The second sums over a finite spin ring and the local microscopic label transitions, then compares a numerical sine transform with the predicted tails. The analytic thermodynamic-limit statements are in the proof. [Exact enclosures](verification.txt) · [Separate finite-chain checks](crosscheck.txt) · [Work log](log.md) · [Execution record](trace/replay.json)

We ran the registered PC-1362 checker on the written package. It stopped at the input-format check for Solution.lean, with no assigned score or level. It did not run a Lean proof or assess the one-dimensional construction. [Official output](check_output.txt) · [OpenPhysics verification package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-001362/tests/verifier)

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex assisted with the mathematics, implementation, literature comparison and drafting. Text licensed under CC BY 4.0 and original code under the repository's Apache 2.0 license.
