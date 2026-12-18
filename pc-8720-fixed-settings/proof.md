# The fixed-setting detector threshold and a characterization of universal erasures

Denis Titov · Independent researcher · PC-8720

## 1. Statement

Keep $m,n\ge2$ input choices, with arbitrary finite click alphabets. A detector erases the entire ideal local outcome. For independent erasures at equal efficiency $\eta$, the answer to [PC-8720](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8720) is

$$\boxed{\eta_c(m,n)=\frac{m+n-2}{mn-1}}. \tag{1}$$

At equality every nonsignalling ideal behaviour gives a local experiment after the losses. For every strict excess there is a finite-dimensional quantum violation, using a maximally entangled state and projective measurements for the ideal experiment. All trials count. The alphabet and dimension may depend on the excess.

Here is a somewhat stronger statement. Call the constant probabilities of Alice clicking, Bob clicking and both clicking $a,b,c$, with $\max(0,a+b-1)\le c\le\min(a,b)$. Loss flags are independent of the ideal outcomes conditional on the inputs, though the two flags may be correlated. For ideal nonsignalling behaviour $P(i,j|x,y)$, the observed probabilities are

$$
cP(i,j|x,y),\quad (a-c)P_A(i|x),\quad
(b-c)P_B(j|y),\quad 1-a-b+c
$$

for the four flag cases (both, Alice only, Bob only, neither). Such a loss law sends **every** quantum experiment to the local set exactly when

$$(mn-1)c\le(m-1)a+(n-1)b. \tag{2}$$

The same criterion holds with every nonsignalling experiment in place of every quantum experiment. We prove this by forcing a local table with few rejected coincidences to use essentially only stars. Section 6 gives the exact version for arbitrary profiles of setting-dependent erasures.

## 2. Local model, including the boundary

This is the guessed-input method of [Massar and Pironio, Theorem 1](https://arxiv.org/abs/quant-ph/0210103), with weights for the three-parameter version. Under (2) we can split $c=u+v$, $u,v\ge0$, with

$$(n-1)u\le a-c,\qquad (m-1)v\le b-c.$$

Indeed the sum of the two capacities $(a-c)/(n-1)$ and $(b-c)/(m-1)$ is at least $c$ by (2). Use these deterministic detection masks, with outputs filled in by shared randomness.

* With weight $nu$, Alice clicks everywhere. Bob clicks only on a uniformly chosen column $y_0$. Sample $j$ from $P_B(\cdot|y_0)$ and fill every Alice row $x$ by an independent sample from the conditional $P(i|x,y_0,j)$. Conditionals at zero-probability values may be chosen arbitrarily. Every row has its correct marginal even when Bob is silent.
* With weight $mv$, interchange the parties, keeping just one uniform Alice row.
* Use weight $a-c-(n-1)u$ for Alice alone, $b-c-(m-1)v$ for Bob alone, and $1-a-b+c$ for neither. On a sole clicking side sample its prescribed marginals.

These nonnegative weights sum to one. Each cell has coincidence mass $u+v=c$ with the prescribed joint law, and the single-side probabilities give the other terms in Section 1. The construction uses no quantum assumption.

## 3. A Bell inequality for word outputs

For each row and column write its index starting from zero in $h=\lceil\log_2 m\rceil$ and $k=\lceil\log_2 n\rceil$ bits respectively. Use the following output alphabet on each side.

* A single symbol $\perp$ denotes no click.
* A click is an entire $hk t$-bit word, indexed by an address-bit pair $(i,j)$ and a repetition $\ell=1,\ldots,t$. Denote the bits by $A_{ij\ell}$ and $B_{ij\ell}$.

At cell $(x,y)$ a double click is **bad** if at least one block $(i,j)$ has at most $3t/4$ wins under the rule

$$A_{ij\ell}\oplus B_{ij\ell}=x_i y_j. \tag{3}$$

There are no bad events on other flag patterns. All these predicates depend only on the observed cell and outputs. Write $C$ for the uniformly averaged coincidence probability, $J$ for the uniformly averaged bad probability (unconditional), and $A,B$ for the uniformly averaged Alice and Bob click probabilities. Each is linear in the unconditional data. The local bound is

$$C-4J\le\frac{(m-1)A+(n-1)B}{mn-1}. \tag{4}$$

**Proof.** It suffices to check deterministic tables, folding every local coin into the hidden variable. Such a table has $r$ clicking rows and $s$ clicking columns, hence $rs$ coincidences. It may give an arbitrary correlated word for each local setting. Let $z$ be the number of bad cells.

If $r,s\ge2$, take any two clicking rows and any two clicking columns. Some address bit $i$ distinguishes the two rows and some $j$ distinguishes the two columns. In that block the four target parities in (3) XOR to one at each repetition. The four actual parities XOR to zero since each local answer occurs twice. Thus at most $3t$ wins in total are possible on the four cells. One cell must be bad. Counting incidences of rectangles with bad cells gives

$$z(r-1)(s-1)\ge {r\choose2}{s\choose2},\qquad 4z\ge rs.$$

The left side of (4) is then nonpositive. If $s=1$, the required inequality after dropping the penalty and clearing denominators is

$$(mn-1)r\le n(m-1)r+m(n-1).$$

The slack is $(n-1)(m-r)\ge0$. The $r=1$ case is symmetric, and a silent side gives zero coincidences. Averaging proves (4). In particular a table can decide all its click flags and all word coordinates jointly. Independence of different blocks under a local explanation was never assumed.

## 4. Quantum violation with the input counts unchanged

Share $hkt$ independent copies of $|\Phi^+\rangle=(|00\rangle+|11\rangle)/\sqrt2$. For setting $x$, Alice uses $Z$ for $x_i=0$ and $X$ for $x_i=1$ on every qubit $(i,j,\ell)$. For setting $y$ Bob uses $(Z+(-1)^{y_j}X)/\sqrt2$. Encode signs by bits via $(-1)^{\rm bit}$. This specifies **one product-basis measurement per original input**. There are exactly $m$ and $n$ input choices. The joint state is maximally entangled in local dimension $2^{hkt}$.

In each coordinate the correlator is $(-1)^{x_i y_j}/\sqrt2$. Hence the ideal win probability at each fixed cell is $w=(2+\sqrt2)/4>17/20$. Within a block the quantum wins are independent at that cell. The one-sided Hoeffding bound gives probability at most $\exp[-2t(w-3/4)^2]\le e^{-t/50}$ for a failed block. A union bound gives

$$A=a,\quad B=b,\quad C=c,\quad J\le c hk e^{-t/50}.$$

The external losses operate on the two whole words. For

$$\Delta=c-\frac{(m-1)a+(n-1)b}{mn-1}>0,$$

choose any integer $t>50\log(4chk/\Delta)$, with natural logarithm. Then (4) is strictly violated. The proof uses finite measurements at every positive gap. No limiting distribution or conditioning on detection is required.

With independent equal efficiencies $a=b=\eta$, $c=\eta^2$, the gap equals $\eta(\eta-\eta_c)$ with the value in (1). Section 2 covers $\eta=0$ and equality as well. This proves the asserted infimum. For independent unequal efficiencies, substitute $c=ab$ in (2).

For clarity, the concentration estimate here and below follows by applying the exponential Markov inequality to the negative of a sum of $t$ independent Bernoulli variables with mean $w$. For a threshold $0<v<w$, minimizing $e^{\lambda t v}(1-w+w e^{-\lambda})^t$ over $\lambda>0$ gives $\exp(-tD(v\Vert w))$, where $D=v\log(v/w)+(1-v)\log((1-v)/(1-w))$. As a function of $v$ this has value and derivative zero at $w$ and second derivative $1/(v(1-v))\ge4$, giving $D\ge 2(w-v)^2$.

For a concrete check at $m=n=3$, choose $\eta=501/1000$ and $t=512$. A binomial lower-tail estimate using success probability $17/20$ in place of $w$ bounds each block's failure probability by less than $10^{-8}$. The left side of (4) minus the right side exceeds $0.00050098$. This is an existence construction with very large outcomes. The check file evaluates the rational sum, as well as other examples.

## 5. A shorter word

We can reduce the word length to order $\log(mn)+\log(c/\Delta)$, so the sufficient dimension is polynomial in $mn$ and $c/\Delta$ with large exponents.

Let $R={m\choose2}{n\choose2}$ and choose an integer

$$L>\max\{32\log R,\ 400\log(4cR/\Delta)\}.$$

There are $L$ pairs of binary functions $f_\ell$ on the rows and $g_\ell$ on the columns such that every rectangle is separated in at least $L/8$ coordinates. A coordinate separates a rectangle when each function takes different values on the corresponding pair. Indeed choose all values as independent fair bits. The separating count for each rectangle is binomial with mean $L/4$. The chance of fewer than $L/8$ is at most $\exp(-L/32)$ by the same deviation bound. Sum over the $R$ rectangles and **fix one successful design before the trial**. Exhaustive search is finite.

Use one entangled pair per coordinate, with actual bits of the settings in (3) replaced by $f_\ell(x),g_\ell(y)$. For each rectangle incident to the observed cell, test that cell's win fraction only on the separating coordinates of that rectangle. Mark the cell bad if any of these tests fails the strict $>3/4$ requirement. All four cells in a rectangle use exactly the same separating indices for its test, so the counting proof still holds. A quantum failure has probability at most $e^{-L/400}$ per test, hence $4J\le4cR e^{-L/400}<\Delta$. No independence between different tests is needed. The local dimension and number of ideal outcomes per setting are now $2^L$.

## 6. General erasure profiles on an input graph

The preceding argument has a structural form. Let $G$ be any finite bipartite graph on the two input sets. Its edges are the pairs at which joint output laws are specified. Include each single-setting marginal. Fix a valid profile of click probabilities $a_x,b_y,c_{xy}$ (nonnegative probabilities for all four flag patterns on each edge), independent of the ideal outcomes given the inputs. Use Section 1's rule on each edge. The tested data are local if they are restrictions of shared-randomness response tables.

For a deterministic mask $(U,V)$ of live rows and columns, record its vertex indicators and their products on edges. Write $K_G$ for the convex hull of the records for which $G[U,V]$ is a forest, allowing isolated vertices.

**Claim.** The following three statements are equivalent.

1. The profile belongs to $K_G$.
2. Erasure by this profile makes every compatible family of ideal edge laws with consistent one-vertex marginals local.
3. Erasure by this profile makes every finite-dimensional ideal quantum experiment local, with arbitrary finite ideal outputs.

*From 1 to 2.* Choose a mask in the convex decomposition. On each live tree sample a root from its marginal, then sample children conditionally along its edges. This gives every prescribed edge distribution on that tree by induction. Isolated live vertices use their own marginals. Silent vertices output $\perp$. Mixing recovers all specified data, since at a live vertex the same marginal holds under every incident mask. Statement 2 implies 3.

*From 3 to 1.* For each simple cycle of length $s$ (even, $s\ge4$), allocate a separate block of $t$ entangled pairs. Order its vertices cyclically from 0 to $s-1$. Vertex $i$ uses the observable $\cos(i\pi/s)Z+\sin(i\pi/s)X$ on this block. Inputs outside the cycle use arbitrary fixed observables there. Request equal signs on consecutive edges and opposite signs on the closing edge. On $|\Phi^+\rangle$ the equal-sign correlator for real planar observables is the cosine of the angle difference. The quantum success probability on every cycle edge is therefore

$$\frac{1+\cos(\pi/s)}2>1-1/s,$$

since $\cos u\ge1-u^2/2$ and $\pi^2<4s$. Each setting has one output word across the blocks. Erase the word as a unit. For an edge on that cycle, call its block failed if both parties click and its fraction of successes is at most $1-1/s$.

The sum of these failure probabilities over all cycle-edge incidences tends to zero with $t$ by independent repetition and the finite number of cycles. Every local deterministic mask containing a fully live cycle must incur at least one such failure, by multiplying the requested signs around that cycle and summing over the repetitions. Thus in any local decomposition the total weight of masks outside the forest family is at most the indicated sum. Replacing all those masks by the silent mask gives a point of $K_G$ within that sum of the prescribed profile in maximum norm. Locality for every $t$ implies membership in the closed finite hull. If there are no cycles, a deterministic ideal output already tests whether the flags admit a joint table, and all masks are forests.

In particular if the distance from the hull is positive, some finite $t$ suffices. The profile itself may already be nonlocal as a flag table. No assumption of independent hidden flags in a putative local model is used. For $G=K_{m,n}$ the forests are precisely masks with at most one live row or at most one live column. Section 2 and the zero-bad version of the count in Section 3 explicitly evaluate this hull on the constant-profile slice.

### Example and separate check on a sparse graph

Suppose the tested graph is a single even cycle on $s\ge4$ vertices. Here the critical equal independent efficiency is $(s-2)/(s-1)$. Indeed a proper live set with $v$ vertices has at most $v(s-2)/(s-1)$ live edges. For $v\ge1$ this follows from the bound $v-1$ and $v\le s-1$. A forest mask must be proper. Taking expectations compares $s\eta^2$ with $s\eta(s-2)/(s-1)$. At equality, with probability $s(s-2)/(s-1)^2$ omit one vertex uniformly and let all others click, otherwise silence everyone. Every vertex has the desired click probability and every edge the desired coincidence probability. Independent thinning covers lower efficiencies. This example concerns only the tested cycle edges when $s>4$.

## Scope

The measurement words are single ideal outcomes. Independent erasures of individual bits, a fixed number of outputs, qubits of bounded total dimension, and optimizing finite resource costs are different constraints. The proof targets the one-erasure-per-side model of PC-8720. In particular it gives no new efficiency claim for fixed two-qubit sources.
