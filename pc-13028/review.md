# Internal review of the uniform claim

The target is [Xie, §4.1.1, Question 4.11](https://arxiv.org/pdf/2511.12111#page=10). The integer must bound both the last tested iterate and the number of classes for every non-flexible map of the given degree. [Theorem (1)](proof.md) implies exactly this with the maximum of two integers. It makes no claim of injectivity.

## A second check of the uniformity argument

Here is another route from the lemma of §3 to the desired quantifiers. It checks the risk that successive reference maps might have exceptional sets of periods escaping to infinity.

If no common integer works even for the compressed data, for each $m$ choose $m+1$ pairwise nonconjugate maps $f_{m,j}$, $0\le j\le m$, in $U$ agreeing on those data up to $m$. Record the independent complex coordinates of the pairs $(f_{m,j},\overline{f_{m,j}})$ using homogeneous lifts. There are countably many polynomial equalities over $\overline{\mathbb Q}$ in finitely many of these column variables $j$. Take a diagonal subsequence on which each equality eventually has constant truth value, ignoring rows too short for its columns.

These eventual truth values are simultaneously realizable by complex coordinates. Indeed the eventually vanishing polynomials form a proper prime ideal in the countable polynomial ring. If a product eventually vanishes, a factor must eventually vanish by stabilization. Embed the fraction field of the quotient into $\mathbb C$ over $\overline{\mathbb Q}$ by mapping a transcendence basis to algebraically independent numbers and extending over the algebraic part. This realizes the equalities **and** the inequations. Constructible tests over $\overline{\mathbb Q}$ therefore persist. This applies to degree, conjugacy, the flexible locus by the algebraic description in §6 and Chevalley, and each fixed-index test (2). Conjugation need not persist, which is why independent pairs are used.

The resulting complex pairs $y_j\in X$ agree for all $n$ in (2), while their first maps remain pairwise nonconjugate. On the Zariski closure in $X$ of these pairs, every coefficient higher than its common rank still vanishes, and every product at the common ranks still equals its fixed nonzero complex number. Each projection on each irreducible component therefore has constant zero counts. The lemma forces constant moduli on each component. There are only finitely many components, a contradiction. This check shares the dynamical lemma with the main argument and is internal.

## Attempts to break the dynamical step

- A product of all multipliers would vanish on the polynomial locus because infinity is superattracting. Two examples in the first script show this failure. The proof uses the first nonzero product coefficient and all higher vanishing equations together.
- A common product need not freeze the individual factors. The argument uses only that neither factor can vanish. This is sufficient for constant zero counts.
- Two critical points can share one cycle. In $1-(1+b)x^2+bx^3$, $0$ and $1$ form a two-cycle. At $b=2$ both are critical. The count is by cycle length, independent of the number of critical points on it. Divisor inversion and the subsequent finite deletion of exceptional incidences in §3 are essential.
- A family on an analytic disk without new critical cycles can vary. DeMarco's theorem is applied on an algebraic base after finitely many restrictions. Deleting one set for every period without proving finiteness would invalidate this argument.
- The finite base changes for inverse targets may permute branches. They preserve variation in moduli by dominance. Only three sections per never-periodic critical point are used.
- Parabolic fixed points can have multiplicity. The characteristic polynomial keeps their algebra lengths, and only zero multipliers were counted as simple. The rational test includes $z^2+1/4$.

## Evidence and limits

[check.py](check.py) uses Newton identities in a quotient algebra for 20 quadratic examples. [crosscheck.py](crosscheck.py) independently checks divisor inversion on 729 patterns and traces the cubic directly. [Output](checks.txt). These checks test identities and counterexamples to shortcuts. They do not establish the general theorem or run the search of §6.

The [original paper](https://arxiv.org/abs/2205.13258) proves full-spectrum finiteness. The [later survey](https://arxiv.org/abs/2511.12111) distinguishes uniformity from that result. The searches also surfaced [generic small-period reconstruction](https://arxiv.org/abs/2609.07383) and [an arithmetic criterion for exceptional maps](https://arxiv.org/abs/2612.16712). Neither abstract supplies this all-map finite length bound. Priority has not been independently certified. The use of established results is specified in the proof.
