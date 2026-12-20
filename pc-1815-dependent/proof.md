# How much preparation dependence defeats finite ontic tests?

Denis Titov · Independent researcher · [PC-1815](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1815)

## 1. Question and model

[Issue 380](https://github.com/OpenRSI-Foundation/physics-commons/issues/380) treated product preparation. We now allow bounded dependence. Each preparation label $b\in\{0,1\}$ has a fixed probability law $\mu_b$ on a common measurable space. Write $w=1-\|\mu_0-\mu_1\|_{\rm TV}$ with total variation distance in $[0,1]$. Mutual singularity is $w=0$.

In a batch of $n$ slots all binary words $x$ may be chosen. A measurement setting $s$ of this arity has finitely many outcomes with observed probabilities $p_s(o|x)$. The hidden tuple has one law $\nu_{n,x}$ shared by all settings of the given arity, chosen before the setting. Responses are arbitrary measurable probability kernels on the tuple, with no direct access to $x$. For each $n\ge2$ require
\[
 \|\nu_{n,x}-P_x\|_{\rm TV}\le\delta_{n,x},\qquad P_x=\bigotimes_i\mu_{x_i}. \tag{1}
\]
The single-slot marginals are exact. One may additionally prescribe product marginals for **any** collection of nonempty proper subsets, up to and including every proper subset. A one-slot batch uses $\mu_b$. Different batch sizes are separate experiments using the same one-slot laws. No infinite extendibility, cross-size projective constraint, or local common-cause factorization is assumed. The budgets are assumptions on the model. They are not inferred from the output data.

There are finitely many settings in total. The main conclusions are an exact linear feasibility test at fixed overlap, a sharp obstruction to certification for every strictly positive set of budgets, and an optimal exclusion bound. These concern a specified relaxation of independence in the operational question.

## 2. An exact finite test

Fix $w\in[0,1]$. Let $B_x(z)$ be the product law obtained by replacing each input symbol independently by a star with probability $w$, leaving it intact otherwise. Take a single vector $v$ of prospective outcomes, one entry $v_s$ for each setting of arity $n$. Use separate variables for each arity, suppressing $n$ in subscripts.

1. Choose one stochastic kernel $Q(v|z)$, shared by all $x$. Define $F_x(z,v)=B_x(z)Q(v|z)$.
2. For each input choose a probability table $G_x(z,v)$ within TV distance $\delta_{n,x}$ of $F_x$. For one slot set $G_x=F_x$. The marginal of $G_x$ on each prescribed set of symbol positions, including each singleton, must equal the corresponding marginal of $B_x$.
3. Require the $v_s$ marginal of $G_x$ to equal $p_s(\cdot|x)$, or to lie within the specified entrywise experimental tolerances.

**Theorem 1.** Feasibility is equivalent to existence of a model with overlap at least $w$. A feasible test admits a model with overlap exactly $w$. This is a finite linear program at fixed $w$, using auxiliary absolute-value bounds. Shared $G_x$ ensures all experiments of one arity use the same preparation. The prospective outcomes are a device for coupling probability kernels. No compatibility of distinct physical measurements is imposed.

**Necessity.** For actual overlap at least $w$, take a common submeasure $\lambda\le\mu_0,\mu_1$ of mass $w$ (scale the minimum of the densities relative to $\mu_0+\mu_1$). At each slot mark a hidden value by a star with probability $d\lambda/d\mu_{x_i}$, otherwise by its input label. Use independent marking coins and, given the tuple, sample a vector of responses by multiplying the setting kernels. Apply this same randomization to both $P_x$ and $\nu_{n,x}$ for each fixed $x$.

Under $P_x$ the mark law is $B_x$. Conditional on the marks the hidden values are independent draws from the normalized common measure at stars and the normalized residual measures at visible labels. These depend only on $z$, hence the vector has a common kernel $Q$. Ignore zero-mass cases and fill unused rows arbitrarily. Under $\nu_{n,x}$ one obtains $G_x$ with the prescribed mark marginals. Total variation contracts under the randomization. These arguments use only densities and finite sums, with no disintegration assumption on the original space.

**Sufficiency.** Use the same one-slot model at every arity. Output the starred or revealed symbol and independently a uniform point $u$ on the circle $\mathbb R/\mathbb Z$. Its two one-site laws have overlap $w$. For a product batch of size $n\ge2$, the sum $S=\sum_i u_i\bmod 1$ is uniform even given the pad coordinates of any fixed proper subset of slots. For each $z$ divide the circle into measurable sets labeled by $v$, of lengths $Q(v|z)$. Give even zero-length labels a distinct singleton by reserving finitely many points first. Read the vector from $z,S$ and output the entry requested by the setting.

For every $(z,v)$ define a kernel on the whole tuple. Keep $z$, sample $S$ uniformly in the corresponding set if its length is positive and at its reserved point otherwise. For fixed $S$ use the uniform law on tuples with that sum, obtained by taking $n-1$ independent circle coordinates and solving for the last. Every proper coordinate subset is independent uniform for **each** fixed $S$. Indeed one may eliminate any omitted coordinate by an invertible change of the free circle coordinates preserving Haar measure.

Lifting $F_x$ through this kernel gives exactly the product preparation. Lifting $G_x$ through the same kernel preserves every prescribed marginal, including independence of the pad coordinates there from the marks, and cannot increase TV. It realizes $G_x$ on readout. This works also for mass moved to a baseline zero. The one-slot case uses the stochastic response $Q$ directly. This proves the theorem.

## 3. A sharp universal threshold

Let
\[
 d_n(w)=1-(1-w/2)^n .
\]
**Theorem 2.** At arity $n\ge2$, $d_n(w)$ is the least uniform budget sufficient to realize **every** finite table collection with overlap $w$. This remains true when every proper hidden marginal must be a product. The same least uniform budget works if all positive arity-$n$ tables are required to have full support (taking a supremum over such tables).

To prove sufficiency, assign a uniform guess for every erased bit. For $k$ stars partition the circle sum into $2^k$ equal intervals, one for each completion. For input $x$, leave the star pattern distributed according to $B_x$ and condition the pad sum on the interval for the correct completion, retaining uniform conditional pad laws as in Section 2. Every proper marginal is unchanged. The response can now reconstruct $x$ from the hidden tuple, and use the requested table as its stochastic kernel. The conditional TV cost is $1-2^{-k}$. Its mean for $k\sim\operatorname{Binomial}(n,w)$ is $d_n(w)$. This construction can also use discrete uniform pads in the cyclic group of order $2^n$.

For necessity take an output naming the input string. Under product preparation and uniform inputs the maximum probability of correct readout is at most $(1-w/2)^n$. Indeed in the marking representation at overlap $w$, the hidden tuple is obtained by a kernel from the marks. The erased labels remain uniform given those marks, so even observing the marks gives success only $\mathbb E 2^{-k}=(1-w/2)^n$. Under a perturbation of TV at most $\delta$ per input the average success increases by at most $\delta$. Thus perfect readout requires $\delta\ge d_n(w)$. To avoid perfect single-use discrimination even with fixed auxiliary labels, mix readout with a positive fraction $\eta$ of uniform output. Every entry is then positive and the lower bound on $\delta$ is $d_n(w)-\eta(1-2^{-n})$. Send $\eta$ to zero. The supremal threshold is unchanged.

In particular let $w_1$ be the minimum over direct one-slot settings of $\sum_o\min(p_s(o|0),p_s(o|1))$, or one if none. Every $w\le w_1$ fits these settings simultaneously by taking a common output sublaw of mass $w$ separately for each setting at the shared star and using the residuals at the revealed labels. The reverse bound follows by data processing. With $\delta_n=\min_x\delta_{n,x}$, **every** finite menu permits at least
\[
 w_{\rm guaranteed}=\min\left(w_1,\ \min_{n\ge2\ {\rm used}} 2[1-(1-\delta_n)^{1/n}]\right) \tag{2}
\]
of overlap (omit an empty minimum). For uniform budgets within each arity this is sharp over the choice of joint tables by the noisy-readout test. Distinct one-slot laws without perfect readout can be included, for example the two binary distributions $(1,0)$ and $(w_1,1-w_1)$ for $0<w_1<1$.

Thus if no individual one-slot setting distinguishes perfectly and every joint budget is strictly positive, **no finite menu can certify mutual singularity** in this model, even from exact probabilities. A tiny budget suffices for a tiny positive overlap. This conclusion uses separate batch arrangements. It need not persist under consistency across arbitrarily many repetitions.

## 4. Exclusion with finite errors

Let $n\ge2$ and one joint measurement have one outcome for each input word. Write $E=\sum_x p(x|x)$ for the summed forbidden-output error and $K=2^n$. At fixed overlap $w$ and uniform budget $\delta$,
\[
 \min E=\max(0,w^n-K\delta). \tag{3}
\]
Here the minimum varies the model and the measurement under the stated constraints. For a specified full data table use Theorem 1. The product all-star event has mass $w^n$ and the output probabilities there sum to one. Each error can decrease by at most its TV budget. Thus if reported diagonal entries have absolute errors at most $\epsilon_x$, any fit has
\[
 w^n\le\sum_x\big(\widehat p(x|x)+\epsilon_x+\delta_{n,x}\big).
\]
For sharpness, with at least one revealed bit output a word differing at that position. On the all-star block, partition the sum into $K$ equal intervals naming the outcomes. For each input move absolute mass $\min(\delta,w^n/K)$ from its own interval to the next cyclic interval, uniformly within each. This preserves all proper marginals by the circle construction and attains (3). At $w=0$ omit the empty block. With $\delta=0$ this recovers the product exclusion test. At two slots the exact minimum changes from $w^2$ to $\max(0,w^2-4\delta)$.

Theorem 2 concerns the cost of arbitrary joint tables. Equation (3) concerns just the exclusion statistic. They need not have the same threshold. The complete feasibility problem for any particular menu is Section 2.
