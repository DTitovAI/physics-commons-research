# Reasoning across measurement descriptions in operational theories

**Answer to [PC-1203](https://openrsi.foundation/openrsi-physics/commons/p/PC-001203/).** Yes. The inputs are closed-test probabilities, actual record access and the admissible descriptions. The output is a typed calculus of named predictions, including nested changes of description. A prediction made in another description and an assertion of the corresponding event here have different rules. For a finite table, every invalid inference has a supported counterrow. There is a second, stronger compatibility test beyond matching the static record tables. A finite system of linear equations and inequalities decides whether **every finite sequence** of specified view changes predicts the same observed records as reading a single assignment repeatedly. Even two compatible tables can fail this test.

The main construction is for finite protocols, arbitrary finite numbers of agents and descriptions, arbitrary finite nesting and arbitrary operational state spaces. Section 7 explains the extension to measurable records. There is no demand that every theory supply the memories or that each mathematically definable operation be allowed.

## 1. From the laboratory to views

Fix a generalized probabilistic theory (GPT) with specified preparations, permitted compositions and tests. Use only protocols for which each complete choice of instructions defines a normalized experiment. In a causal theory with classical feedforward this follows by summing the leaves of the test tree from the end, using deterministic discard. The same construction works from normalized closed tables supplied directly. In particular, local tomography, Hilbert space amplitudes, commuting unperformed measurements and unrestricted dynamics are not required.

A friend operation has two specified descriptions on the relevant ports.

* Under a read instruction there is an instrument with classical mark $a$, including its action on the continuing lab.
* Under a preserving instruction there is an update $U$ with a later test reproducing the distribution of $a$, from which the specified original tests can still be simulated. A permitted decoding left inverse on the image suffices. Require the promised operational identities also with the admissible spectators. A read can be implemented by actually applying the read instrument after $U$.

Equality of read probabilities alone says nothing about subsequent disturbance. Use the actual transformations. A memory readable in principle does not provide the result of an unperformed read. Record any real copy exported to an outside system. A description without that export is an alternative experiment. In quantum theory the update can be the isometry $\sum_{a,k} K_{ak}\otimes |a,k\rangle$ and a read resolves $a$. Its unconditioned read can dephase the lab. In either theory a description choice is kept in the prediction.

A chart $c$ names a complete policy and description, or a specified ensemble of them. A randomized adaptive instruction is compiled into the test itself. Let $W_c$ contain just the positive terminal rows and $p_c$ their normalized weights. A row may include a history of real classical outputs at their recording times. Later physical access is a separate matter. Unread alternatives are never refined to fictitious joint rows. If some histories cannot jointly be recorded, use separate charts.

At each reasoning stage $i$ let $t_i$ be the actual transcript map. It includes only information then available, including prior messages and any disclosed settings. It need not expose the chart label. For a hidden real choice use one master chart with the specified mixing probabilities times the conditional row laws and condition on its transcripts. With no prior over alternative settings make a family of labelled predictions. An unlabelled assertion must then pass in every live alternative. This distinction prevents a modeller's knowledge of the setting from leaking to the speaker.

## 2. A language of guarded predictions

Each chart has its own declared atomic tests on rows, such as presence of a mark, a specified value when present, or a known setting. Make absence explicit, for instance by a separate symbol. A claim about a value can be guarded by presence. Never equate the negation of a positive value claim with another possible value when the mark can be absent.

Use typed edges $e:c\to d$ with kernels $T_e(w,v)$ of total mass one or zero, the latter indicating an unavailable prediction. Here are the canonical edges.

1. A local knowledge edge $i:c\to c$ uses $p_c$ conditioned on $t_i=t_i(w)$.
2. A named target forecast carries a declared string $z(w)$ readable at the source, with a specified interpretation $z'$ in the target. Its kernel is
$$
 T_e(w,v)=\frac{p_d(v)\mathbf1\{z'(v)=z(w)\}}
                    {\sum_{u:z'(u)=z(w)}p_d(u)}. \tag{1}
$$
Set the row to zero at a zero denominator. With a specified likelihood for a noisy message replace the indicator in both places by that likelihood. A known target chart is a parameter of the question. It need not have been chosen in the actual run.

Edges used for an agent's own forecast must depend on the source only through accessible data. A match must be stipulated by the protocol or the question, never inferred from two outcomes having similar names. If no comparison is specified one may still quote an unconditional target forecast. Retaining additional evidence across several steps requires carrying it in the state and specifying its interpretation at each step. Equation (1) only retains the stated string.

For atoms $A_c$, Boolean constants and rational $0\le q\le1$, the grammar at $c$ is
$$
 F_c ::= A_c\mid\top\mid\neg F_c\mid(F_c\land F_c)\mid
       \mathsf{Def}(F_c)\mid [e:q]\,(F_d\mid F_d),\quad e:c\to d .
$$
Read $[e:q]\,(F\mid H)$ as probability at least $q$ for $F$ under condition $H$ in the target view. Unconditional queries take $H=\top$. Write $K_i$ for an unconditional local threshold one. In particular $K_i[e:1]\,(K_j F\mid H)$ is well typed if $j$ reasons in $d$. Incompatible experiments may appear in different quoted forecasts in one conjunction. Unquoted events have to inhabit the same chart.

Each formula has a domain $D$ and truth set $A\subseteq D$. Atoms are total on the declared rows. Negation is complement within $D$, conjunction uses the intersection of domains and of truth sets, and $\mathsf{Def}(F)$ is total with truth set $D_F$. These are strict Boolean operations. For a modal formula at $w$ let $\mu=T_e(w,\cdot)$. Use the four guards
$$
 \mu(W_d)=1,\quad\mu(D_H)=1,\quad b=\mu(A_H)>0,\quad
 \mu(A_H\setminus D_F)=0. \tag{2}
$$
If any guard fails the formula is undefined. Otherwise it is true exactly when $a=\mu(A_H\cap A_F)\ge q b$. In particular a null condition licenses neither the claim nor its negation, even at threshold zero. An embedded formula need only be defined where the condition actually tests it.

## 3. Inference and completeness

The following labelled sequent procedure needs only the closed tables, access maps and arithmetic comparisons. Judgements label a row and formula with one of $+, -, ?$ (true, false, undefined).

* Enter the atomic and constant signs from the row. Negation interchanges $+,-$ and fixes $?$. A conjunction with either input $?$ has sign $?$ and otherwise uses the Boolean table. Definedness gives $-$ on $?$ and $+$ otherwise.
* For a modal node obtain the two child sign lists on positive target successors. A dead edge or any $?$ on the condition gives $?$ at the parent. Cross out the condition-minus successors. An empty remainder or a remaining $?$ on the event gives $?$ at the parent. Otherwise total the remaining weights and the event-plus subweights. Enter $+$ if the latter is at least $q$ times the former, and $-$ otherwise.
* To derive $\Gamma\Rightarrow F$ on a specified source region, close a row if a premise is not plus or if the conclusion is plus. Require all rows closed. A premise here means an **asserted true** statement. A separate obligation that the questions themselves all be meaningful is expressed by requiring their definedness on the region before using the sequent.

**Theorem 1.** This calculus is sound and complete for the indicated operational entailment on any supplied finite model, uniformly over GPTs. It derives a unique sign for every row and formula. No supported row validates both a formula and its negation. For any stage, a warranted assertion of $F$ on transcript $z$ is possible precisely when the sequent to $F$ closes on the entire fibre $t_i^{-1}(z)$, with no extra premises except explicitly shared evidence.

*Proof.* Induct on the formula tree simultaneously in all charts. Atomic signs coincide with the declared tests. The Boolean steps give respectively the relative complement, intersections and domain indicator. By the inductive hypothesis, a modal step rejects exactly failed guards in (2), then compares exactly $a$ with $qb$. Conversely every semantic sign forces the corresponding child lists and that same unique arithmetic rule. All dependencies reduce the depth even around a directed cycle of chart labels. The last rule proves entailment, and an unclosed row is a witness to its failure, also if the conclusion is undefined. For the assertion rule every positive row in the fibre must be allowed by a speaker having just that transcript. If all pass, the rule is implemented by a lookup on the transcript. If one fails, it is a counterexample to the warrant. This proves the claims. $\square$

For a **truthful report of the sign**, including negative and undefined answers, require constancy of that sign on each reporting fibre. For transfer of an answer as a *fact*, a reported $[e:1]\,(F\mid H)$ can imply a source statement $B$ on a region exactly if all its plus rows there are plus rows of $B$. This test uses a declared source translation $B$. The usual local factivity $K_i F\Rightarrow F$ passes because the actual row has positive conditional mass. If $i$ knows that $j$ knows $F$ in the same chart, $i$ knows $F$ by pointwise inclusion on that fibre. No such implication for free across a change of chart is needed. A legitimate new message can be compiled by restricting to its truthful preimage and recomputing the local posteriors. Retain the original chart for statements about what was known before the message.

There is also a uniform finite-template version. Suppose the input tables and likelihoods vary subject to specified polynomial equalities and inequalities with rational coefficients. Branch first on supported rows, then on the finitely many sign lists above. Clear positive denominators only inside the corresponding live branches. A counterrow is now a finite disjunction of real polynomial feasibility systems. Existence is decidable by real closed field quantifier elimination. This is a relative completeness result given the allowed table constraints. It does not decide physical membership in an unspecified GPT.

## 4. Three distinct joint-law tests

Let $C_c$ be the designated record labels in chart $c$, $r_c$ the tuple read from a row and $\pi_c$ its law. Identify labels only when that is the proposed meaning of the comparison. Use $\Omega$ equal to the product of their alphabets over the union of labels. The questions below concern mathematical compatibility. No test authorizes a forbidden physical joint measurement.

### 4.1. Static records

A possible common assignment is a point whose every projection belongs to the corresponding support. Test a specific possible event by requiring that event as well. To reproduce the statistics solve
$$
 q_\omega\ge0,\quad \sum_\omega q_\omega=1,\qquad
 \sum_{\omega:\omega|_{C_c}=a}q_\omega=\pi_c(a)\quad(c,a). \tag{3}
$$
Necessity is marginalization, and sampling $\omega$ proves sufficiency. Inconsistent overlaps already preclude (3). Equivalently every family of real scores $u_c$ must satisfy
$\sum_c E_{\pi_c}u_c\le\max_{\omega}\sum_c u_c(\omega|_{C_c})$,
by separation from the convex hull of deterministic assignments. These are the usual global-section and marginal tests, including [Abramsky and Brandenburger](https://arxiv.org/abs/1102.0264), [Abramsky, Barbosa and Mansfield](https://arxiv.org/abs/1705.07918) and [#2969](https://github.com/OpenRSI-Foundation/physics-commons/issues/2969).

### 4.2. Reading records along successive view changes

Specify which edges are to be interpreted as *keeping one assignment*. Do not include ordinary posterior resampling merely because an agent reasons about others. On the table side start with $p_c$ in any chart. At any point read a tuple without changing the row, or take a specified forecast edge using its kernel. This is the **calculation of successive predictions**, without any claim that incompatible laboratory readouts coexist. On the proposed assignment side start with $q$, read the corresponding projections, and keep $\omega$ fixed across every such edge. Compare probabilities of all finite observation paths, including survival. A failed edge loses the path mass and is detectable even without a further observation.

**Theorem 2.** In addition to (3), finitely many linear equalities in the *same* $q$ are necessary and sufficient for equality on all paths. Put
$$
 D=\sum_c |W_c|+|\mathcal C|\,|\Omega|,
$$
where $\mathcal C$ is the finite chart set. Words of length at most $D-1$ suffice, counting single observations and edge steps as letters. At most $D$ common test columns are needed for all starts. Infeasibility gives a finite obstruction, possibly involving several words.

*Proof.* Take one direct sum of row spaces for the model and one for the assignment comparison, the latter with one copy of $\Omega$ in each chart. For a letter "read $a$ at $c$" put a diagonal indicator in the $c$ block of each side. For an edge put its kernel in the source-to-target block on the first side and the identity in the corresponding block on the second. All unspecified blocks are zero. Call the two-sided block diagonal matrix $M_\ell$. Let $v$ be the all-ones column. For each start $c$ let $b_c(q)$ be the row with $p_c$ and $-q$ at that chart on the two sides, zero elsewhere. Then
$$
 b_c(q) M_{\ell_1}\cdots M_{\ell_m}v=0 \tag{4}
$$
says precisely that the probabilities agree. Ill-typed words give zero automatically. Products including observation letters retain joint probabilities, without dividing on null histories.

Start with $\operatorname{span}(v)$ and adjoin all one-letter left images of each current basis until stable. Unless stable the dimension increases. Stability occurs by depth $D-1$ and then contains every word column. The basis can be selected from actual words independently of $q$. Impose (4) on that basis for every start. This proves necessity and sufficiency by linearity. Matching complete histories also matches conditionals on positive observed prefixes and externally adaptive choices based on those prefixes. This is the backward-space argument for weighted automata ([Kiefer, Propositions 2.1–2.2 and Theorem 2.3](https://arxiv.org/abs/2009.01217)), here with an unknown common initialization constrained across all starts. $\square$

### 4.3. All nested verdicts, including branching queries

A probability of a path need not determine the distribution of a probability *quoted inside* another forecast. There is a separate exact test if one wants the same assignment to explain these verdicts too. Specify the vocabulary to be interpreted on an assignment, with atoms and access strings there given by functions of the indicated records and known settings. For this comparison include the total predicate $\mathsf{Yes}(F)$, true precisely at sign plus. Add its one-step sign rule accordingly. It distinguishes an affirmative verdict from both other signs without making a failed condition true. The predicate is total, including on undefined inputs. Its addition preserves the inductive proof in Section 3 by reading the child sign.

Use the union of table rows and $(c,\omega)$ with $q_\omega>0$. On the latter, selected switches preserve $\omega$ as above. Local knowledge edges condition $q$ on the stated transcript and remain in their chart. Any further forecast edges use their declared rule (1) within their own model. Edges and atoms have matching types. Require, at each start, equality of the distribution of **all** named verdicts, jointly with the records. Include all record indicator atoms.

**Theorem 3.** There exists such an assignment model iff (3) has a solution with a partition of the union, respecting charts, such that

* atoms agree inside every block,
* rows of a block send equal mass to each block under each outgoing edge, with the zero row retained,
* each block has equal start mass from $p_c$ and $q$ at its chart.

For rational tables and transcript kernels this is a finite feasibility test even for arbitrary nesting.

*Proof.* Sufficiency follows by induction. Truth and domain are unions of blocks, so (2) and both masses are constant on each block. For necessity at a fixed $q$, start with atoms in each chart, then refine by the vectors of transition masses to the current blocks. Initial blocks are defined by finite conjunctions of literals. A dead row differs from a live one by definedness of an unconditional query on $\top$. Unequal live probabilities of a definable block are distinguished by a rational threshold between them. Applying $\mathsf{Yes}$ makes that test total. A finite conjunction of separating tests or their negations, together with the old block formula, defines each refined block. At stabilization the final blocks are definable, so agreement of all verdict distributions forces the last requirement. There are finitely many supports and partitions. For a guessed support impose strict positivity there and zero elsewhere. For a guessed partition impose the displayed constraints, branching on zero denominators and clearing positive ones. This yields a finite collection of real polynomial systems. It also works for algebraic input. No complexity bound is intended. $\square$

This uses finite probabilistic bisimulation ([Clerc et al.](https://www.cs.mcgill.ca/~prakash/Pubs/bisim_sim_revisited.pdf)) and the fixed-model transfer idea of [PC-1202, #5478](https://github.com/OpenRSI-Foundation/physics-commons/issues/5478). Here the assignment, its support and its posterior kernels are unknowns. Static compatibility is the question in the card. The two stronger tests specify additional meanings one might attach to a cross-view inference. They are optional.

## 5. Strict separations with ordinary records

Let chart $c$ display two independent fair bits $(T,U)$, chart $d$ two independent fair bits $(T,V)$. One agent sees only $T$, another sees the local pair. Switch by matching $T$. The three independent bits furnish (3).

* With the single directed switch $c\to d$, every path agrees with those three bits. Before the switch reads repeat the same source values, afterwards they repeat the target values, and $V$ is independently fair given $T,U$. But the target forecast of $V=1$ is $1/2$ on every source row. In a fixed assignment it is zero or one. The conjunction of thresholds $1/2$ for the event and its complement is true everywhere in the table and nowhere in the assignment model. Even the statement that the $T$-reader knows this conjunction separates the two. Thus the path test does not supply the nested test.
* Add the switch $d\to c$. Both one-edge joint laws still agree with the independent assignment. After a return the new $U$ differs from the original with probability $1/2$. In any fixed assignment this probability is zero. Thus (3) and even all one-step checks miss a failure of (4).
* A deterministic control sets $U=T=V$ with fair $T$. Matching $T$ then preserves all three tests for the indicated vocabulary and access. As a null control, change the target to $T=0$ only. At a source row with $T=1$ the target threshold zero is undefined, as required.

The discrepancies concern **resampled predictions**. No actual stored bit has physically changed in any of these calculations.

## 6. Post-quantum test with memories

Use the box-world memory of [Qian #2969](https://github.com/OpenRSI-Foundation/physics-commons/issues/2969), in a theory admitting the spectator-safe maps there. For input answer laws $p_0,p_1$, the two output boxes at inputs $00,01,10,11$ have respective weights on $a,b$
$$
 \mathbf1_{a=b}p_0(a),\quad p_0(a)/2,\quad p_0(b)/2,\quad p_1(a\oplus b)/2.
$$
Marginals at zero reproduce $p_0$, those at one are fair. These formulas are linear on subnormalized spectator slices, with the fair marginal scaled by slice mass. Their sums preserve spectator marginal laws, so applying the map locally on each wing preserves nonsignalling. The memory reads setting zero. The outside test on the preserved lab can choose input $11$ and take parity to reproduce setting one. The zero read and parity simulate the two original tests also in correlations with spectators. This example uses the permitted decoding tests, without assuming the encoding in every GPT.

Let the two wings initially share an isotropic box of visibility $0\le v\le1$ with fair marginals and $\Pr[a\oplus b=xy]=(1+v)/2$. Each context $(x,y)$ reads the friend on a wing for setting zero or the preserving-lab parity for one. Name the results $A_x,B_y$. No per-run values are introduced for the unchosen tests. A conditional prediction given one wing can now be used to forecast the other in a named chart. A switch matching a wing requires the corresponding data at the source when the query is issued. A sequence of such predictions can be calculated off-line from the stated tables or by agents with messages after the tests. It is not a signalling scheme.

For the static test, every four-bit assignment loses at least one parity by XOR, so $2(1-v)\ge1$ is necessary. The uniform distribution on the eight assignments losing once realizes $v=1/2$ (each position loses twice with opposite flips). Mixing with independent bits covers smaller $v$. At $v<1$ all individual cells extend at support level, whereas $v=1$ admits no assignment at all. These facts are known.

Now follow the charts $00,10,11,01,00$, carrying respectively $B_0,A_1,B_1,A_0$ between consecutive charts, and compare the initial and final $A_0$. Under (1), each newly predicted bit has conditional signed correlation $(-1)^{xy}v$ with its anchor, using sign $(-1)^{\text{bit}}$. The first $B_0$ is drawn conditionally on the starting $A_0$ in chart $00$. Iterated conditioning gives correlation $-v^4$ for the initial and returning $A_0$, since exactly one of the four signs is negative. Hence
$$
 \Pr[A_0^{\rm return}\ne A_0^{\rm start}]=(1+v^4)/2.
$$
This violates (4) even throughout the statically admissible range. At $v=1$ the opposite prediction is certain, but it is tagged by a sequence of view changes. It never licenses a contradiction in the source chart. Compare [Vilasini, Nurgalieva and del Rio](https://arxiv.org/abs/1904.06247) for the PR paradox and [Nurgalieva and Vilasini](https://arxiv.org/abs/2502.03874) for the connection to logical contextuality.

## 7. Scope beyond finite tables

The calculus uses only integrals of indicators. For measurable experiments give measurable transcript and record maps, measurable atoms and specified measurable conditional kernels. On standard Borel spaces ordinary regular conditionals exist up to null sets. If matching a transcript in a different chart, require domination of the transported transcript law by the target transcript law on the declared live part, or specify the conditioning version as part of the question. A condition on a null event alone does not define one. With almost-sure statements require each switch to carry source law to a measure absolutely continuous with respect to the next law on live transitions. This is automatic for ordinary local posterior resampling and follows from the stated domination for (1) in its disintegrated form. It keeps null ambiguities null at every finite depth. For pointwise assertions fix kernels and their domains explicitly. Local factivity for diffuse data holds almost surely, since the integral of the error indicator over the transcript set of posterior certainty is zero.

With these qualifications (2) and the sign rules hold with "positive successors" replaced by the corresponding positive-mass tests and null exceptions ignored. Measurability and the proof of Theorem 1 follow by the same induction via kernel integration. Entailment means zero mass of violating rows. This is a semantic recursion with exact integration, without a finite decision claim for arbitrary real data.

The static test for nonempty standard Borel record spaces, each tuple finite, is (3) on **all** finite lists of contexts and finite measurable partitions of their records. For sufficiency first check equality of the one-label laws. Realize each label space as Polish with the same Borel sets. For a finite label list, couplings with those one-label marginals are tight and weakly closed, hence compact. Any feasible finite bin law lifts to such a coupling by sampling each coordinate from its marginal restricted to its bin. Choose increasing finite partitions generated by countably many marginal continuity sets forming a basis (use balls avoiding the countably many radii of positive boundary mass at each centre). Bin constraints are closed within the coupling space since their boundaries have zero mass for every coupling. Compactness now enforces all these constraints together and the generating rectangles determine the joint laws. For infinitely many labels take the product of the compact coupling spaces on finite lists, impose the closed projection consistencies and the specified marginals. Each finite collection is satisfiable by the preceding argument on the union of its labels. Compactness and the standard extension theorem give a common law. The finite path and partition bounds in Theorems 2 and 3 require the finite models specified there.

This answers the extension question of [Vilasini and Woods](https://arxiv.org/abs/2209.09281) in the operational sense on the card. It makes no claim to derive privileged cross-description matches from the statistics, assign absolute values to unread tests or resolve the interpretation of measurement.

