# One missing layer forces a uniform loss in parity bias

Denis Titov (DTitovAI) · [PC-91653](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91653) · [Problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16470)

## Statement

Let $x_1,\ldots,x_m$ be independent fair bits. Qubit 1 encodes $x_1$ in $Z$ and qubit $i\ge2$ encodes $x_i$ in $B_{x_{i-1}}$, where $B_0=Z$, $B_1=X$ and bit $b$ has eigenvalue $(-1)^b$. The target is $h=x_2\oplus\cdots\oplus x_m$. Each party has one input qubit and may retain local quantum memory. In a layer they use local instruments in parallel and then broadcast their outcomes. Later choices can depend on all previous broadcasts. Shared classical randomness is allowed. There is no quantum communication, initial shared entanglement or postselection.

**Theorem.** With $T=m-1$ layers or fewer, for every $m\ge2$,
$$
c_m=\sup(2\Pr(\hat h=h)-1)
\ \le\ 1-\tfrac12(1-1/\sqrt{2})^3 < 0.987437 .
$$
In particular the error is at least $(1-1/\sqrt{2})^3/4$. This bound is uniform. No optimality of the constant is claimed.

[Tebyanian and Sun, Theorem S2 and the paragraph following its proof](https://arxiv.org/abs/2612.44697) established a strict gap at each length and asked about uniformity. Their Proposition S3 uses the first appearance of a nonscalar effect for error-free protocols. Here a fixed threshold for the cumulative effect gives a quantitative argument. Two issues are that a weak measurement can be followed by an adaptive refinement and that the target is just one parity bit. We control the first by a conditional martingale and the second by overlap of two posterior suffix laws.

## 1. Transcript effects and the posterior

Pad a short protocol by idle layers. Condition on shared coins, including any shared source for generating correlated local random choices. It suffices to bound success with the coins revealed. Private local memory and unread outcomes can be carried by local channels. Write $\mathcal F_t$ for the transcript through layer $t$ and use the actual joint law of labels and transcript.

At each fixed history let $E_i(t)$ be the effect on the **original** input qubit of site $i$ of all its local operations along this branch, with the earlier broadcasts in its controls fixed. In channel notation this is the adjoint of the composite local branch map applied to the identity. For discrete records the likelihood at a fixed label string is the product of the local traces against the input states. The branch maps factor because all controls are fixed on the history. At site $i$, the effects $E_i(t+1;y)$ of the next local outcomes sum to $E_i(t)$ by trace preservation after summing the instrument. They do not depend on simultaneous outputs elsewhere. This argument permits arbitrary changes in local memory size. Set $E_i(0)=I$ and omit zero-weight histories.

Define
$$
b_{i,a}(t)=\frac{\operatorname{tr}(E_i(t)B_a)}{\operatorname{tr}E_i(t)}
\quad (a=0,1),\qquad b_i(t)=(b_{i,0}(t),b_{i,1}(t)).
$$
At site 1 put the unused second coordinate equal to zero. Positivity gives $\|b_i(t)\|_2\le1$ by the qubit Bloch ball. The input ensemble averaged over all strings is $I/2^m$. Indeed, average from the final bit backwards, since the two equiprobable states form a basis for either value of the preceding bit. The same argument with any fixed label prefix leaves the whole remaining suffix maximally mixed in product form.

For a fixed transcript the posterior is the Markov chain with initial probabilities $(1+(-1)^b b_{1,0}(t))/2$ and kernels
$$
K_i^t(a,b)=\frac{1+(-1)^b b_{i,a}(t)}{2}\qquad (i\ge2). \tag{1}
$$
To see this, multiply the input prior by the product likelihood and divide by $\prod_j(\operatorname{tr}E_j(t)/2)$. The resulting factors already have row sum one. This last fact means all factors strictly after a label can be summed out, even when earlier broadcasts determined which instruments were used later.

Here are two consequences under the transcript law.

* Conditional on $\mathcal F_t$, next-layer outputs are independent over sites with local law $\operatorname{tr} E_j(t+1;y)/\operatorname{tr}E_j(t)$. This follows by taking the ratio of mixed-input transcript probabilities at the two times.
* For any $i\ge2$, conditioning **also** on $x_{i-1}$ preserves that law on the whole suffix $i,\ldots,m$. Indeed the posterior probability of $x_{i-1}$ after the next layer, computed from (1), uses only the effects through site $i-1$. Given the past, this reweights only the simultaneous outputs strictly to the left of $i$. Thus the next suffix outputs are conditionally independent of $x_{i-1}$ given the past. Moreover
$$
\mathbb E[b_i(t+1)\mid\mathcal F_t,x_{i-1}]=b_i(t). \tag{2}
$$
The trace denominators cancel against the local law and the child effects sum to the parent. Equation (2) applies at every layer, even after the earlier sites have disclosed the basis.

For general outcome spaces the same calculation uses trace-normalized densities. Explicitly, at a fixed past rescale the parent effect to trace two, scaling its cumulative branch map with it. The positive matrix measure of its children has total this parent. Use half its trace measure as the next-outcome probability kernel. The Radon–Nikodym density of the matrix measure has trace two almost everywhere, has mean equal to the parent, and serves as the next normalized effect. Null sets for the scalar measure are null for every input by positivity. Multiplying those local kernels gives the mixed-input layer law, and the label likelihood density relative to it through time $t$ is the product of the traces of the normalized effects against the respective inputs. This follows inductively by composing the conditional branch maps (equivalently, doing the density calculation for the cumulative instrument). All calculations of (1)–(2) thus hold almost surely with integrals. One can alternatively use the finite-outcome attainment reduction in Lemma S2 of the cited paper for this model.

## 2. From a local deficit to parity error

Set $q=1/\sqrt{2}$. On a final record, choose **any** $i\ge2$ as a function of that record, and reveal $x_1,\ldots,x_{i-1}$ to the decoder for free. Write $a=x_{i-1}$ and $p_b=K_i^T(a,b)$. Let $P_b$ be the distribution of the remaining label string $y=(x_{i+1},\ldots,x_m)$ starting from $x_i=b$ in (1). These kernels define $P_b$ even for a zero-weight alternative.

For $i<m$, their total variation distance is at most
$$
\frac{|b_{i+1,0}(T)-b_{i+1,1}(T)|}{2}\le q,
$$
because the first suffix bit has this distance and the rest is drawn from the same kernel given that bit. For $i=m$ the distance is zero. For each identical $y$ the alternatives $x_i=0,1$ have opposite parities. The conditional error, even with the revealed prefix, is at least
$$
\sum_y\min(p_0P_0(y),p_1P_1(y))
\ge \min(p_0,p_1)(1-q)
=\tfrac12(1-q)(1-|b_{i,a}(T)|).
$$
The inequality follows by bounding each minimum below by the product of the two separate minima. Averaging, any transcript-measurable choice $I\in\{2,\ldots,m\}$ satisfies
$$
2\Pr(\hat h\ne h)\ \ge\ (1-q)\,\mathbb E[1-|b_{I,x_{I-1}}(T)|]. \tag{3}
$$
Revealing the suffix labels here is unnecessary. Pairing the two alternatives suffices.

## 3. A first crossing that cannot use the simultaneous prefix

At the first $t\in\{1,\ldots,T\}$ with some $i>t$ satisfying $\|b_i(t)\|_2\ge q$, take $I$ to be the **largest** such $i$. If no crossing occurs, take $I=m$. On this latter event $\|b_m(T)\|_2<q$ and the deficit in (3) exceeds $1-q$.

Fix a crossing event $C_{t,i}$ specifying its time and chosen site. Given the past, it is determined by the current outputs of $i,\ldots,m$ alone. This is the reason for the largest-index rule. All earlier tests used only the past, and smaller simultaneous indices never veto $i$. Before the crossing, $\|b_{i-1}(t-1)\|_2<q$, since $i-1>t-1$ (at time zero all coordinates vanish). Thus (1) bounds both conditional probabilities of $x_{i-1}$ given the past below by $\alpha=(1-q)/2$, including when $i-1=1$. The same bound holds given
$$
\mathcal G_{t,i}=\sigma(\mathcal F_{t-1},\text{layer }t\text{ outputs at }i,\ldots,m)
$$
on $C_{t,i}$, by the suffix independence in Section 1. Both $C_{t,i}$ and $b_i(t)$ are measurable for this conditioning. We have not conditioned on the simultaneous prefix outputs to obtain the lower bound on the two probabilities.

For fixed $a=x_{i-1}$ the unit disk and (2) give
$$
\begin{aligned}
\mathbb E[1-|b_{i,a}(T)|\mid\mathcal F_t,x_{i-1}=a]
&\ge \mathbb E[1-\sqrt{1-b_{i,1-a}(T)^2}\mid\mathcal F_t,x_{i-1}=a]\\
&\ge 1-\sqrt{1-b_{i,1-a}(t)^2}.
\end{aligned} \tag{4}
$$
The second inequality uses convexity of $w\mapsto 1-\sqrt{1-w^2}$ and the martingale iterated to $T$. The right side depends only on $\mathcal G_{t,i}$ and $a$. We may therefore first apply (4) at the full layer and then average back to $\mathcal G_{t,i}$.

Let $u\le v$ be the two squared coordinates of $b_i(t)$ in increasing order. On $C_{t,i}$ they obey $u+v\ge q^2$. Put $f(r)=1-\sqrt{1-r}$. Each coordinate serves as the wrong axis for one of the two predecessor values. Their weighted cost is bounded below by
$$
(1-\alpha)f(u)+\alpha f(v)
\ \ge\ \alpha f(q^2)+\frac{1-\alpha}{2}u+\frac{\alpha}{2q}(v-q^2)
\ \ge\ \alpha(1-q).
$$
Here the two tangent lines are at $0$ and $q^2$, with $\sqrt{1-q^2}=q$ and $1-\alpha\ge\alpha/q$. This proves a conditional deficit of at least $(1-q)^2/2$ on each crossing event, after averaging as specified. Summing over these disjoint events and the no-crossing event gives this same unconditional lower bound for the expectation in (3). There is no division by the number of sites or layers.

Substitution in (3) proves the theorem. The argument covers $m=2$ directly. It uses the strict one-layer delay of broadcasts, so with $m$ layers the final site need no longer be ahead of time on the no-crossing event. Sequential perfect readout with $m$ layers is consistent with the bound.

## Scope and checks

The statement concerns the uniform, independent labels, the two indicated Pauli bases and one copy. It allows repeated local operations. The exact values of the optimal biases at large lengths are not determined here. The [companion checks](check.py) test posterior factorization, selection, conditional refinement, and the parity comparison on finite protocols. The proof above is analytic.
