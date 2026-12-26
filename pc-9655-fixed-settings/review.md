# Internal proof audit · PC-9655

**Scope.** Section 1 specifies the same-setting constraints even when the number of copies grows. The general theorem is a reduction. The answer is affirmative on the class in Section 6. The construction in Section 7 changes the experiment as the cutoff changes.

**Attempts to falsify the argument**

* The image of a closed cone under restriction can fail to be closed. Here a basis of context indicators has bounded diagonal evaluations along every convergent sequence of restrictions. This gives a bounded matrix in that fixed basis, justifying separation.
* Products of compatible data are evaluated only across disjoint blocks and only when every factor is compatible. Within each tensor factor in the orbit sum, distinct setting supports cancel under a permutation of a single outcome alphabet. The surviving symmetrized terms share one context. This remains true if some settings have just one outcome.
* One cannot condition a general weakly positive matrix on unmeasured outcomes and silently reuse the data. In (4) fillers are positive sums of compatible squares. Expansion, permutation symmetry and (3) bound the absolute error before evaluating any mixed product. No lower probability bound or independence of matrix entries is used. The bound also handles empty or zero-mass spectator choices.
* In (5) the selector uses the word of the auxiliary histories only to define a subset of all histories. Weak positivity is imposed on every subset. Its value is computed by linear expansion. No adaptive setting probability is invoked. The two-slot selector example uses a deliberately nonfactorized signed test array only to check the algebraic identity, without assuming it represents a physical behaviour.
* In the contradiction the unknown mixed positive numbers need not factor or stay small. Each coefficient is compared to its counterpart for the very same set of positions. The constant term is covered by the empty set. The order of choosing k before m matters.
* A negative expectation alone cannot exclude strong positivity. The proof also requires a separating tensor. For example the noisy parity box in the test already has a negative interval difference at visibility 3/4. The use of two separate hypotheses is explicit.
* Orthogonal padding is applied to a finite list of indicators for each copy number. The signed diagonal extension can depend on the copy number. The cutoff construction allows a different local law for each restricted list because it is used only to evaluate one fixed linear functional on the spanned indicator.

The checks in [check.py](check.py) use exact sums. They do not constitute external verification. The paper most directly compared is credited in Section 8, including its parity and projection arguments.
