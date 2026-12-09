# Research log · December 9, 2026

Read the public PC-1423 question and cross-checked the official participant instructions, including the meaning of a recorded branch, permissible classical labels, exact product return and failure handling. The current public card is open and has no community solution. The project-wide comparison included 376 issues and 1,795 comments at 11:28 UTC.

Constructed a finite repeated-retry protocol using a separating Pauli test. Checked that every conditional qubit after replacing the catalyst is obtainable from a single ordinary protocol with fresh source copies, even if the carried register develops correlations. Replaced arbitrary classical probabilities by finite dyadic tests. Keeping finite retry and block counts gives inequality (3); its proof also produces a lower bound on the probability of an ordinary heralding event. The free replacement is a mixed stabilizer state.

Compared earlier bound-magic results, Luo's odd-dimensional examples and the exact-catalyst argument for entanglement purification by Zang and collaborators. A broader prior-art search identified Ao, Philip and Streltsov. Their general conversion theorem already gives the qualitative conclusion after bounded retries. The manuscript credits that implication explicitly and presents the finite-copy bound separately.

The exact arithmetic replay, its UTC time, file hashes, and the output of the official checker on the actual submission are in the accompanying trace. The model and human were not evaluated for an official benchmark score. The formal Lean proof file for the full verifier is absent. An ordinary derivation is available for mathematical audit.
