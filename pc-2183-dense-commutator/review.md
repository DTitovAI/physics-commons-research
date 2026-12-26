# Internal review of PC-2183

**Does the obstruction survive extra finite-dimensional levels?** Density alone does not allow intersecting an eigenspace and assuming the intersection is dense. The proof first lifts a basis of the finite-dimensional exception and removes the projected error. On the remaining two levels the quadratic identity for $H$ holds on the inputs. The vector $Af$ need not lie in that subspace.

**Can one run out of fresh directions?** Each induction step discards a finite-dimensional space and the first two images needed for orthogonality. Bounded spectral truncations have unbounded rank in each of the three chosen spectral sets. No uniform bound on their spectral radius or on the Gram inverse is needed. Summability of inverse gaps is never assumed.

**Are the complex prescriptions consistent?** The functional on the second argument of the inner product is conjugate linear. Prescribe values only on an independent list. The repeated value at $Hx$ follows from the commutator at $x$. The scalar values in (5) are real. Skew symmetry on the resulting list extends by sesquilinearity.

**Could the result be merely symmetric?** The canonical inputs secure density. For each sign the auxiliary construction targets a dense list with vanishing error, using a new bounded extension for each input. The two closed ranges then give skew-adjointness. The construction does not assume that canonical vectors form a core for the time operator. For bounded $H$ that stronger claim would contradict the orbit calculation in §6.

**Product domains.** For a canonical input, $Hf$ belongs to the union domain, and $Af$ has bounded spectral support. Closing the skew map retains these two facts on the canonical span. The argument does not exchange a limit with an unbounded product.

**Checks and limits.** [The program](check.py) tests the extension rules on rational real slices with repeated levels, inverse integer samples and square integer samples. It checks all skew pairings, the commutator on selected vectors, shifted-range approximations of both signs and a failing two-level example. No finite matrix is claimed to have scalar nonzero commutator on the whole space. The proof handles the infinite-dimensional and complex assertions. These are internal checks only.
