# Exact hidden-state overlap from finite probability tables

Denis Titov · Independent researcher · 9 December 2026

### The operational question

An experimenter chooses one of two preparation procedures on each of several independent runs and measures the joint output. For each setting $s$, the data are a normalized table $p_s(o\mid x)$ with $x\in\{0,1\}^{n_s}$, $n_s\ge1$, and a finite outcome set. There are finitely many settings. Each preparation has one hidden-state law $\mu_b$ on a common measurable space. Independent choices give product laws, and each measurement has a normalized measurable stochastic response to the hidden tuple, with no additional access to its preparation labels. Responses may depend on the measurement context. Write $\omega=(\mu_0\wedge\mu_1)(\Lambda)=1-\|\mu_0-\mu_1\|_{\rm TV}$, using total variation distance with range $[0,1]$. Zero overlap means mutual singularity.

We first give the operational test requested in PC-1815. We then solve its overlap maximization analytically for **every binary translation-covariant two-copy four-outcome table**, including noisy versions of the Pusey–Barrett–Rudolph (PBR) experiment.

### Finite feasibility and the exact test

For $q\in[0,1]$, a binary erasure channel transmits each bit unaltered with probability $1-q$ and outputs a common symbol $*$ with probability $q$. Denote its transition probabilities by $B_q(z\mid b)$, $z\in\{0,1,*\}$. There is a model of overlap at least $q$ fitting every entry within $\epsilon$ **if and only if** there are row-stochastic decoders $R_s(o\mid z)$ on the finite sets of partially erased words, satisfying
$$
\left|p_s(o\mid x)-
 \sum_z R_s(o\mid z)\prod_{i=1}^{n_s} B_q(z_i\mid x_i)\right|\le\epsilon . \tag{1}
$$
For fixed $q$ this is a linear feasibility problem. The project supplies this finite erasure formulation as a target. The one-copy channel domination is a known consequence of Doeblin minorization. [Makur and Singh](https://arxiv.org/abs/2309.08475) · [Physics Commons PC-1815](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1815)

To prove necessity, form the common part of the laws using the smaller of their two densities relative to $\mu_0+\mu_1$. If $\omega\ge q>0$, scale that part to a measure $\nu$ of mass $q$. Conditional on an erasure, sample the original hidden state from $\nu/q$. Conditional on a surviving $b$, sample from $(\mu_b-\nu)/(1-q)$. This gives the original law. At $q=0$ use the two original laws on surviving inputs. At $q=1$ the two laws coincide. Conditional experiments of zero probability can be assigned either original law. Apply these kernels independently to the coordinates and average the original response. The resulting stochastic decoder gives (1) even when the original space is infinite. Conversely take the three symbols as the hidden space and use the stated decoder as the response. The two preparation laws then have overlap exactly $q$. The finite feasible set in $(q,R)$ is compact, so the maximum is attained. Feasibility at a larger erasure probability implies feasibility at a smaller one by erasing further after the first channel. Interval data can replace each absolute-error constraint by its measured lower and upper limits.

For a specified setting with $d_s$ outcomes the completely erased word has input-independent mass $q^{n_s}$. Its contribution to each outcome is at most the smallest predicted probability of that outcome over all inputs. Summing and setting $q=\omega$ therefore gives
$$
 \omega^{n_s}\le \sum_o\min_x p_s(o\mid x)+d_s\epsilon. \tag{2}
$$
In exact data, every fitting model has overlap zero precisely when at least one measurement has, for every outcome, some input excluding it. For the converse, suppose each setting has an outcome $o_s$ with $\min_xp_s(o_s\mid x)>0$. Choose one common $0<q<1$ sufficiently small that $a_s=1-(1-q)^{n_s}\le\min_xp_s(o_s\mid x)$ for all settings. On *any* word with an erasure output $o_s$; on a fully visible $x$ use the distribution $(p_s(\cdot\mid x)-a_s\delta_{o_s})/(1-a_s)$. This constructs an exact model of positive overlap. The degenerate empty menu is feasible for every $q$. An exact model always exists on the two hidden labels alone by supplying each true word to the specified table. This ensures the singularity conclusion is nonvacuous. PBR established the conclusive-exclusion obstruction and its noise upper bound for independent preparations. [Pusey, Barrett and Rudolph](https://arxiv.org/abs/1111.3328)

### Closed formula for the whole two-copy family

Suppose the output is a two-bit word and $p(y\mid x)=p_{y\oplus x}$, with $p_{00},p_{01},p_{10},p_{11}\ge0$ summing to one. Define
$$
 m=\min_{a,b}p_{ab},\qquad M=\min(p_{00},p_{11})+\min(p_{01},p_{10}),
 \qquad P=p_{00}+p_{11}-p_{01}-p_{10}.
$$
The largest hidden-state overlap consistent with this entire table is
$$
 \boxed{\omega_{\max}=\min\{2\sqrt m,\ 2M,\ 1-\sqrt{|P|}\}. \tag{3}
$$
If one also specifies single-copy tables, take the further minimum with each single-setting common mass $\sum_o\min(p(o\mid 0),p(o\mid1))$. Necessity follows by one-copy channel domination. For sufficiency the same erasure preparations realize all these single-copy settings with their own response kernels. Thus the word “largest” includes a realizing model for the whole menu.

Here is a constructive derivation. Average any feasible decoder under simultaneous bit flips of the input, surviving labels and output. Erasure flags are left in place. The decoder becomes translation covariant and still gives the table. Set $h=q^2/4$, $t=q(1-q)/2$. Two erasures contribute $h$ to each cell. If only the first bit survives, there are two flip weights $u_0,u_1$ with $u_0+u_1=t$. This contributes $u_a$ to each cell $(a,b)$ because the missing bit is uniform after symmetrization. If only the second survives it contributes $v_b$, where $v_0+v_1=t$. The no-erasure word can produce any remaining nonnegative masses; their sum is $(1-q)^2$. Thus feasibility is equivalent to
$$
 p_{ab}\ge h+u_a+v_b,\qquad u_a,v_b\ge0,\qquad u_0+u_1=v_0+v_1=t. \tag{4}
$$
These equations also suffice at $q=0,1$ by omitting branches of zero weight.

Write $u_0=t/2+U,\ v_0=t/2+V$, and $d_{ab}=p_{ab}-(h+t)$. Setting $S=U+V,\ D=U-V$ converts (4) into
$$
 -d_{11}\le S\le d_{00},\qquad -d_{10}\le D\le d_{01},
 \qquad |S|+|D|\le t.
$$
Both intervals must be nonempty. The least possible $|S|+|D|$ is the sum of their distances to zero. Thus with $g=h+t$, their distance test is
$$
 (g-\min(p_{00},p_{11}))_+ +(g-\min(p_{01},p_{10}))_+\le t.
$$
Using $g-t=h$ and $2g-t=q/2$, this last condition is equivalent to $m\ge q^2/4$ and $M\ge q/2$. Nonemptiness of both intervals is $\min(p_{00}+p_{11},p_{01}+p_{10})\ge q-q^2/2$, or $(1-q)^2\ge |P|$. These are precisely (3). Choosing the point closest to zero in each interval explicitly reconstructs $U,V$ and the decoder. Depending on the data, any of the three terms can be the active bound. For $(.4,.1,.1,.4)$ the parity term gives $1-\sqrt{3/5}$; for $(.04,.04,.46,.46)$ the middle term gives $4/25$.

### Realizable ideal and noisy experiments

Use the PBR preparations $|0\rangle,|+\rangle$ and two independent copies. In computational ordering $00,01,10,11$ the four normalized measurement vectors are proportional to $(0,1,1,0)$, $(1,-1,1,1)$, $(1,1,-1,1)$, $(1,0,0,-1)$. They are orthogonal. Their probabilities give the XOR table $(0,1/4,1/4,1/2)$. Changing one input bit always leaves outcomes of positive probability in common. An available single-copy $Z$ measurement distinguishes the procedures statistically without perfect discrimination. No quantum measurement on a single copy can distinguish these nonorthogonal preparations with certainty. The example uses Hilbert space to demonstrate physical realizability. Formulas (1)–(4) take only observed probabilities as input.

Suppose the joint device replaces its outcome by a uniform random word on a fraction $\eta$ of trials, leaving the single-copy device intact. Its four difference probabilities become $(\eta/4,1/4,1/4,1/2-\eta/4)$. Formula (3) gives $\sqrt\eta$ for the joint data, since $(1+\eta)/2\ge\sqrt\eta$ and $P=0$. Including the stated $Z$ test gives $\min(\sqrt\eta,1/2)$. If all single-copy quantum measurements are available with separate response functions, the extra cap is $1-1/\sqrt2$, by the trace distance of $|0\rangle$ and $|+\rangle$. In either menu, at $1\%$ joint white noise, $10\%$ overlap is both allowed and the largest possible. Equation (2) accommodates bounded errors in measured probabilities without assuming the white-noise law. All conclusions use the product-preparation assumption and the specified measurement menu.

The ideal PBR table, its upper-bound mechanism, and binary erasure domination have established precedents. The closed form (3), its constructive attaining kernel, and its application to an arbitrary translation-covariant table are the additional calculations here. The ontological assumptions differ from the preparation-uninformativeness and unrestricted-model questions already discussed in other Commons threads. [Issue 256](https://github.com/OpenRSI-Foundation/physics-commons/issues/256) · [Issue 154](https://github.com/OpenRSI-Foundation/physics-commons/issues/154)
