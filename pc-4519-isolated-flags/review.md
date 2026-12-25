# Internal scope and attempts to falsify the result

## What the claim answers

The card asks for a constant-depth family with disconnected support or superpolynomial mixing with constant probability under the given sparsification. A single fixed four-qubit gate repeated in parallel qualifies. The representative optimization problem mentioned on the card is an example. Nothing here determines what happens for its specific one-round circuits.

* **Choice of radius before sampling.** Even a very large fixed radius depending on the family or accuracy contributes only a polynomial to (2). Disconnection holds with probability tending to one for every fixed choice.
* **Choice of accuracy and budget.** The natural ceiling satisfies the hypothesis for every fixed positive accuracy. A factor of the block count more samples even drives the actual error to zero in probability. The statement would change if an algorithm could choose an arbitrarily large budget solely to restore connectivity. For this family Section 5 shows why that qualification matters.
* **Could a cancellation or zero vector cause the apparent failure?** All occurrences of a single label have identical phase. Different labels have disjoint support. The target and its masses are well defined.
* **Could intermediate payload flips connect remote labels?** Any path projects under deletion of payload bits to a walk on occupied labels with steps of size at most the radius. Conversely the all-zero payload point is present for every occupied label. Moves between those representatives have positive acceptance.
* **Could a cheaper stabilizer decomposition remove the problem?** The affine-fiber argument controls entangled stabilizer terms as well. With idle qubits the witness tensored with the zero state is tested on the zero-idle slice of an affine support. The slice has size at most the original size, with equality only if the idle qubits are already fixed. There is no general assumption about multiplicativity. This does not exclude deliberately nonminimal representations or a different sampling method.
* **Typicality versus mean collision rate.** The unconditional mean number of collisions per draw need not be small. Conditioning on a typical first label precedes the union bound. Replacing that conditioning by the mean would not prove isolation.
* **A separate check on the scaling window.** At layer $s=R+1$ the number of possible centers times the mean count per center is asymptotic to $m L_m/((R+1)3^R)$. The probability of avoiding other draws in its ball costs $e^{-L_m}$. These factors explain both logarithms and the prefactor. Layer and intersection estimates are needed to deduce connectivity from this count. The scaling window is an additional result and is not needed for the counterexample.

## Computation

The script generates affine sets by closure under adjoining translates, starting from every point. Every affine space can be built by adjoining a basis successively. It compares the squared radical inequality using integers and checks its equality cases. It enumerates small ordered sample lists with rational probabilities to compare the isolation formula and the second count moment with direct counting. For example, the two-block check includes repetitions and one-bit neighbors. The last displays use floating point for the first-draw formula and a large-size approximation to the mean in the critical layer. They do not simulate huge circuits or establish the limiting distribution.

## Relation to prior work

Bravyi et al., Section 4.2, discuss the Metropolis heuristic, the general irreducibility concern, an expectation for approximate shallow outputs and the exact-output distinction. The precise quantifiers used here come from PC-4519. Bravyi, Gosset and Liu give results under exact-state hypotheses. Koch discusses other sampling methods. The witness is specific to the present blocks, consistent with the known failure of unrestricted extent multiplicativity. The comparison found no previous solution under this task ID. This is an internal check, with no claim of priority beyond the material examined.
