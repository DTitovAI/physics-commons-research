# PC-90144 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T10:16:20Z · plan. Reviewed the public task and prior results. Recorded the target, tests and stopping criteria. The joint planning file was omitted.
- 2026-12-23T10:22:07Z · split. Kumar-Wolf Thm 1 handles 8 real tests at p=r=3, not the 9 constraints of balanced qutrit channels. A binary split into target rank 4 instead has index capacity 14. Composing with the rank drop to 3 handles r<=8 at four outputs, but not three. Testing structural alternatives including direct sums and flag stationary conditions.
- 2026-12-23T10:26:30Z · center. At J=I/n the trace derivative at every fixed flag vanishes. Instead keep a whole cyclic orbit under output unitaries. V_a stacks I, X and Z with Fourier phases. The off-diagonal compression of a Hermitian H is a complex combination of two Hermitian commutator differences, injective modulo scalars. Solve the traceless target by a uniform right inverse and retract to the remaining scalar test on SU(3), where any C3-equivariant map to the plane has a zero. For odd prime output try the cyclic Euler class and a quantitative ball.
- 2026-12-23T10:27:47Z · primepower. Index test for all output prime powers q=p^a. Use characters of E=(Z/p)^a and vary q input unitaries. For a given pair of characters choose two input unitaries X,Z with coefficients 1,1 or 1,nonreal. Generic tuples work simultaneously. Equivariance via the right regular action on U(q). Basu-Kundu Prop 3.3 gives transgressive generators. Regular Chern classes start at cohomological degree 2(q-q/p), above Euler degree q-1. Check p=2 as a separate Stiefel-Whitney case.
- 2026-12-23T10:27:47Z · radius. For S=sqrt(qJ) and delta=||S-I||_F, the perturbation eta=delta(2+delta) controls the residual at zero by sqrt(q)*eta. The derivative deviation on a radius rho skew ball is at most sqrt(2q)*(eta+3*rho). Target eta<=alpha^2/(24q), rho=alpha/(6 sqrt(2q)), alpha a lower singular-value bound of the traceless derivative. At d=q=3 use Weyl modes for alpha>=sqrt(2).
- 2026-12-23T10:29:10Z · specification. Input d, output q, rank at most d in each of exactly q equal terms. Target the fully depolarizing Choi point and its neighborhood, including full rank at d=q=3. Catalogue text omitted. See the linked problem.
- 2026-12-23T10:30:09Z · derivation. Write a frame successively as a tower of unit-sphere bundles. Chern roots give injectivity in degree q-1 directly by the sphere Gysin sequence. At q=3 the independent proof lifts a circle-valued map on SU(3). The Weyl norm estimate uses the sum of three squared distances.
- 2026-12-23T10:31:44Z · diagnostics. Checked the sufficient constants by rational arithmetic and multiplied the finite-field root polynomials in seven sizes. The optional numerical experiment computes the real derivative and corrects the traceless part before a scalar root search. The pinned proposal verifier accepted four full-rank examples and rejected four trivial splits.
- 2026-12-23T10:34:45Z · proof. Final proof. Kept the quantitative Frobenius estimate separate from the singular-value bound and from the existence of the topological zero.
- 2026-12-23T10:34:45Z · review. Checked the scalar obstruction against the earlier interior theorem, singular values, trace normalization and prime-power cases. Uniform correction is local only.
- 2026-12-23T10:34:46Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, Ruskai–Audenaert, equal channel decompositions, the Kumar–Wolf paper and the depolarizing channel. The earlier general interior claim prompted a separate test of its derivative criterion at the specific center. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Checked the traceless target dimension, scale of the radius, the lift in dimension three and the factor of two between real and complex characteristic class degrees. For the optional numerical mode see review.md.

Final reproduction in this folder used Python 3.9.6 with its standard library for the main check.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact checks include the radius constants and character products in seven sizes. The verifier attached to the proposal accepted four additional numerical qutrit examples and rejected four rank controls.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
