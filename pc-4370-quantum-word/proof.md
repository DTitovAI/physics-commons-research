# A sharp success exponent for sequential quantum tests of a sign word

Denis Titov · Independent researcher · PC-4370

**Partial result.** A first success must steer a common quantum ensemble for all second queries. We obtain a dimension-free entropic constraint on that ensemble and a matching asymptotic construction at every visibility. Together with finite-copy local simulations this rules out a fixed copy cutoff for the operational characterization. Gallego et al., Open Problem 3, quantifies over all finite copy counts for the *same* behavior. That question remains open here.

## The experiment

Write $[k]=\{1,\ldots,k\}$, $k\ge2$. Alice has one setting $(i,b)\in[k]\times\{0,1\}$ and one sign output $a$. Bob first enters a word $y\in\{-1,1\}^k$ and receives a success flag $H$. He can subsequently enter $j\in[k]$ and gets a sign $z$. Define $P_{k,p,v}$ for $0\le p,v\le1$ by $\Pr(H=1)=p$ and the branch laws

$$
\Pr(a,z\mid i,b,y,j,H=1)=\frac{1+azv\,{\bf 1}_{i=j}\,y_j^b}{4},
\qquad
\Pr(a,z\mid i,b,y,j,H=0)=\frac{{\bf 1}_{z=1}}2 .
$$

These formulas define the joint law by multiplication even at a zero-probability branch. Alice is fair on both branches. Bob's joint marginal is independent of Alice's setting and the joint law of $a,H$ is independent of $j$. This verifies the prefix constraints. Lowering $v$ from one is a local postprocessing of Bob's successful sign, including when that sign will control later choices. Lowering $p$ is also possible by discarding successes independently and returning the specified dummy sign.

## A dimension-free witness with success conditioning

Here and below the logarithms in entropies are base two. For an arbitrary time-ordered tensor-product quantum experiment define
$p_y=\Pr(H=1\mid y)$, $\bar p=2^{-k}\sum_y p_y$. For $p_y>0$ define the conditional score
$$
g_{yj}=\tfrac12\left(
\mathbb E[az\mid (j,0),y,j,H=1]+
y_j\mathbb E[az\mid (j,1),y,j,H=1]\right),
\quad
g=\frac{\sum_{y,j}p_y g_{yj}}{2^k k\bar p}.
$$
Zero-mass terms are omitted. Take $\bar p>0$. For the proposed behavior $g=v$ and $\bar p=p$. Let $h$ denote binary entropy with its continuous endpoints and put

$$
f(w)=\begin{cases}
1 & -1\le w\le 1/\sqrt{2},\\
h((1-\sqrt{2w^2-1})/2) & 1/\sqrt{2}<w\le 1.
\end{cases}
$$

**Witness.** Every such experiment obeys
$$
\bar p\le 2^{-k(1-f(g))}.
\tag{1}
$$

First suppose Alice has finite dimension. On her system the success of the first instrument steers a subnormalized state $\sigma_y\le \rho$ of trace $p_y$ from her original marginal $\rho$. The same $\sigma_y$ must work for all subsequent $j$. The second measurement splits $\sigma_y$ into two positive operators with sum $\sigma_y$. Divide their difference by $p_y$ to obtain $D_{yj}$ between $-\tau_y$ and $\tau_y$, with $\tau_y=\sigma_y/p_y$.

Represent Alice's binary observables as reflections $A_{jb}$ on one common space. Indeed each Hermitian contraction $B$ has a reflection dilation with blocks $B,\sqrt{I-B^2},\sqrt{I-B^2},-B$ in row order. Embed all states in the same first summand. Put
$$
M_{yj}=(A_{j0}+y_j A_{j1})/2,\qquad
C_j=(A_{j0}A_{j1}+A_{j1}A_{j0})/2.
$$
Using the positive and negative parts of $M_{yj}$ separately,
$$
g_{yj}=\operatorname{tr}(D_{yj} M_{yj})
\le\operatorname{tr}(\tau_y |M_{yj}|)
=\operatorname{tr}\left(\tau_y\sqrt{(I+y_j C_j)/2}\right).
\tag{2}
$$
Here $-I\le C_j\le I$ and the square root identity follows by squaring $M_{yj}$.

Consider the classical-quantum state of the word $Y$ and Alice's system $A$ conditional on success with uniform initial word,
$$
\omega_{YA}=\frac{1}{2^k\bar p}\sum_y |y\rangle\langle y|\otimes\sigma_y
\ \le\ \frac{(I/2^k)\otimes\rho}{\bar p}.
$$
By operator monotonicity of the logarithm on the support (or by regularization), the relative entropy to $(I/2^k)\otimes\rho$ is at most $\log_2(1/\bar p)$. Expanding the same entropy gives
$$
\log_2(1/\bar p)\ge k-H(Y\mid A)_\omega+D(\omega_A\Vert\rho)
\ge k-H(Y\mid A)_\omega .
\tag{3}
$$
In particular no independence of bits **after** success is assumed.

Use a separate thought experiment for each $j$, measuring $C_j$ spectrally to give a real value $Z_j$. These measurements need not be compatible. Strong subadditivity and data processing give
$$
H(Y\mid A)\le\sum_j H(Y_j\mid A)\le\sum_j H(Y_j\mid Z_j).
$$
For a spectral value $x$ let $u=\Pr(Y_j=+1\mid Z_j=x)$ and $L(u)=\sqrt{u^2+(1-u)^2}$. The corresponding conditional mean of the right side of (2) is bounded by
$$
u\sqrt{(1+x)/2}+(1-u)\sqrt{(1-x)/2}\le L(u).
$$
Now $h(u)=f(L(u))$. The function $f$ is decreasing in the weak sense and concave. On the curved part with $t=\sqrt{2w^2-1}$ its derivative is
$-2w\,\operatorname{atanh}(t)/(t\ln 2)$.
The quotient increases by its power series, and the derivative jumps down from zero at the join. Take expectations over uniform $j$ and the corresponding spectral result. Then $g\le\mathbb E L(u)$, hence
$$
H(Y\mid A)/k\le\mathbb E f(L(u))\le f(\mathbb E L(u))\le f(g).
$$
Combining with (3) proves (1).

For an arbitrary tensor-product state of trace one, take normalized finite-rank local compressions of the state approaching it in trace norm. Such a sequence exists by approximating its spectral vectors by finite sums of product vectors and retaining finitely many at a time. Use the original instruments on these embedded states. The resulting Alice data live on a finite initial support, where her effects may be compressed before dilation. Bob need not have finite dimension in the argument. All joint probabilities converge. Equation (1) passes to the limit for $\bar p>0$ and is trivial at zero. It therefore excludes even limits of sequential models when violated.

## Matching the exponential rate

Let $p_Q(k,v)$ be the supremum of $p$ for which this particular full behavior is time-ordered quantum. For $v\le1/\sqrt{2}$ it equals one. Above that threshold write
$$
r=\frac{1-\sqrt{2v^2-1}}2,\qquad m=\lfloor kr\rfloor.
$$
Then
$$
2^{-k}\sum_{d=0}^m {k\choose d}
\le p_Q(k,v) \le 2^{-k(1-h(r))},
\qquad
\lim_{k\to\infty}-\frac1k\log_2 p_Q(k,v)=1-h(r).
\tag{4}
$$
At $v=1$ both bounds are $2^{-k}$.

For the construction share a uniform word $W$ and $k$ independent pairs in $(|00\rangle+|11\rangle)/\sqrt2$. Accept on the first call if $W$ is within Hamming distance $m$ of $y$. Retain $W,y$ and the pairs. Put $c=(1-r)/L(r)$, $s=r/L(r)$. On pair $i$ Alice measures
$$
A_{i0}=cZ+sX,\qquad A_{i1}=W_i(cZ-sX)
$$
with Pauli matrices $Z,X$. On success Bob measures $Z$ on pair $j$ if $W_j=y_j$ and $X$ otherwise. On failure he outputs $+1$. These operations are local instruments with the prescribed order. For either Alice setting on the same index, after multiplying the correlation by $y_j^b$, the value is $c$ on a match and $s$ on a mismatch. The mismatch probability conditional on success for any fixed $y,j$ is the conditional mean distance divided by $k$, some $\eta\le r$ common to all $y,j$. Thus
$$
(1-\eta)c+\eta s\ \ge\ (1-r)c+rs=L(r)=v.
$$
Both successful marginals are fair and different indices are uncorrelated even after conditioning on $W,y$. So independent sign noise on Bob's side gives the full requested law, including its off-diagonal settings. Alice remains fair on failure. At or below $1/\sqrt{2}$ take $c=s=1/\sqrt2$ and always accept, again adding noise as needed.

For the rate use $\binom{k}{m}\ge 2^{kh(m/k)}/(k+1)$, since $m$ is a mode of a binomial variable with parameter $m/k$, with the endpoints interpreted directly. Together with (1) this proves (4) without a claim of exact finite-$k$ optimality in the interior.

## Consequences for operational tests

Use the simulations below, which are shared with the companion PC-4369 submission and included for independent checking. They give ordinary **local** laws, hence finite tensor-product quantum laws (share the finite local table as a classical state). Continuous local randomization adds no issue for finite Bell alphabets since the set of local laws is a finite polytope.

* For every fixed $N$, take $k=2$, $v=1$ and $p=1/4+4^{-N}/(2N)$. Equation (1) excludes sequential quantum models, yet every allowed test through $N$ copies is quantum. This rules out characterizing TOQuant by any finite copy cutoff in this fixed alphabet.
* For fixed noise take $v=\sqrt{10}/4$, so $r=1/4$. Take $k$ a positive multiple of eight with $k\ge16$ and $p=2^{-k/8}$. Since $1-h(1/4)>1/8$ (equivalently $3^6>2^9$), (1) is violated. All tests through $\lfloor 2^{k/8}/3\rfloor$ copies are local. The separation in the success exponent is constant. The unconditional probability of success tends to zero. The following estimate also measures the separation in an unconditional metric.

### Size of the separation in total variation

For this second sequence let $d$ be the infimum over the closure of TOQuant of the maximum, over fixed $(i,b,y,j)$, of the total variation distance of the full output laws. Then
$$
p/256\le d\le p .
$$
Always failing gives the upper bound. For the other direction suppose a competing behavior is within $p/256$ in this metric. Then its average success probability $p'$ is between $255p/256$ and $257p/256$. The score numerator is an average of expectations of functions valued in $[-1,1]$ (use the signed product times the success indicator). Consequently
$$
g'\ge\frac{256v-2}{257}>\frac{\sqrt{29}}7=L(2/7).
$$
For example $v>79/100$ and $\sqrt{29}/7<77/100$. Now $1-h(2/7)>17/128$ by the integer comparison
$7^{896}<2^{1033}5^{640}$. By (1),
$p'\le 2^{-17k/128}=p\,2^{-k/128}\le p\,2^{-1/8}<255p/256$,
a contradiction. Thus the gap scales as the herald probability, with no claim of a constant unconditional gap as $k$ grows.

## What must be simulated in an ordinary Bell test

We prove locality for **all** permitted protocols within the stated copy bounds. Use independent boxes. Condition on the full preparation transcript and coins before the external Bell settings arrive. For any fixed transcript the event imposes local prefix conditions copy by copy, since choices along that path are fixed. Independence gives the corresponding product of conditioned boxes. Untouched boxes keep their original law. If Alice's only operation has been performed there is only a one-party continuation. If Bob's first operation has occurred, his word is fixed. On success share independent fair signs $U_i$, let Alice return $U_i y_i^b$ and Bob return $U_j$ with independent noise as needed. Failure is trivial. If Bob has finished there is only Alice left. Such local resources can be sampled as response tables. A coarse accepted preparation mixes the full transcripts with weights independent of the external settings. This also deals with preparation under communication. There is no conditioning on a later Bell-test outcome.

It suffices to simulate $n$ untouched boxes, first with $v=1$. Fix local coins and any tables from preparation. Pad omitted calls at the end and retain full records before applying the desired output maps. Bob has a deterministic tree for each of his external inputs. It may interleave different copies in any order respecting each first call. Write $S$ for the set of successful copy identities and $s=|S|$. A feasible leaf $\ell$ records the flags and the signs on successes, and thereby all of Bob's choices. Its mass at parameter $t$ is

$$
w_\ell(t)=2^{-s}t^s(1-t)^{n-s}.
$$

At a fixed vector of Alice settings her conditional outputs are independent across copies. A successful copy $h$ queried at $j_h$ fixes $a_h=z_h y_{h,j_h}^{b_h}$ if $i_h=j_h$. Every other output is fair. This conditional law is independent of $t$. The unique all-failure leaf is called silent.

Use a **single prior for every Bob tree**, independent uniform sign vectors $u_h,r_h$ on each copy, and the complete Alice table

$$
A_h(i,b)=u_{h,i} r_{h,i}^{\,b}.
$$

We seek nonnegative densities of leaves with respect to this prior, adding pointwise to one, with the correct mass and the conditional laws just described for all fixed setting vectors. Bob may sample a whole leaf using his external setting and the table. His sampler can depend on his entire tree, as ordinary Bell locality allows. Alice follows her own strategy with this table. For an adaptive Alice transcript, its event tests exactly the settings on that path. Consequently matching all fixed setting vectors jointly on each leaf suffices even for adaptive Alice. No joint agreement on two alternative settings on one copy is required.

The silent leaf can always receive the residual once the other densities are correct and their sum is at most one. For each fixed Alice setting vector the desired total is the independent fair law, as is the prior law. Indeed, with Alice's outputs fixed one can run Bob's normalized conditional tree, since neither later query settings nor cross-copy interleaving change the prefix law. Subtraction therefore gives the correct silent output law and mass. The case $n=0$ is immediate.

## Two uniform bounds for arbitrary trees

For any **specified set** $S$ and any table there is at most one leaf with those flags and $z_h=u_{h,j_h}$ on all successes. Run the tree with those flags and answer each sign from the table at its actual query. This observation is essential even if queries and their order depend on earlier signs.

**First bound.** On a nonsilent leaf condition the prior only on
$r_{h,j_h}=y_{h,j_h}$ and $u_{h,j_h}=z_h$ for every $h\in S$. This gives the correct conditional laws, since all unqueried masks are still independent fair signs. Its normalized density is $4^s$ on that event. Multiply by $w_\ell(p)$. By the one-leaf observation, the sum at any table is at most

$$
\sum_{s=1}^n {n\choose s}(2p)^s(1-p)^{n-s}
=(1+p)^n-(1-p)^n .
$$

For $np\le 1/3$ this is at most $e^{1/3}-2/3<1$. Use the residual rule. In particular for $p=2^{1-k}$ and $k\ge3$ the copy bound $\lfloor 2^{k-1}/3\rfloor$ already grows exponentially.

**Fixed alphabet bound.** Set $q=2^{-k}$ and $D=(1-q)/(1/2-q)$. Let $N\ge1$ be an integer. All tests with $n\le N$ copies are local for

$$
q\le p\le q+\delta_N,\qquad
\delta_N=\frac{1}{2N}\left(\frac{1-q}{D}\right)^N .
$$

Run a baseline tree on the prior with success on copy $h$ precisely when $r_h=y_h$, then $z_h=u_{h,j_h}$. This is an actual time-ordered model at $q$. It partitions the table space into cells $C_\ell$ of masses $w_\ell(q)$. For each nonsilent leaf retain its cell indicator multiplied by $\min(1,w_\ell(p)/w_\ell(q))$. This retains its conditional Alice laws.

Supply any missing mass $\Delta_\ell=[w_\ell(p)-w_\ell(q)]_+$ from the **baseline silent cell** $C_0$. Along the silent path all words $y^0_h$ are fixed. In $C_0$ the $r_h$ are independent, each excluding precisely $y_h^0$, while all masks $u_h$ are unrestricted. For this recipient leaf require in addition the two sign constraints from the first bound on each successful copy, using this leaf's actual $y_h,j_h,z_h$. Under $C_0$ the probability per success of meeting both constraints is at least

$$
\frac12\,\frac{1/2-q}{1-q}=\frac{1}{2D}.
$$

The normalized distribution of this subcell still has the desired Alice laws. A restriction on $r_h$ at an untested coordinate cannot affect that output since its independent $u$ sign is uniform. All conditions factor across copies for this fixed leaf. Add $\Delta_\ell$ times this normalized density, which itself is bounded by $(2D)^s/(1-q)^n$ relative to the original prior.

Outside $C_0$ only retained cells are used. Inside $C_0$ there is at most one contributing leaf per $S$. The total density there is at most

$$
\begin{aligned}
&\frac{\sum_{s=1}^n {n\choose s}D^s
[p^s(1-p)^{n-s}-q^s(1-q)^{n-s}]_+}{(1-q)^n}\\
&\le\frac{(p-q)nD(1+p(D-1))^{n-1}}{(1-q)^n}
\le n(p-q)\left(\frac D{1-q}\right)^n\le\frac12.
\end{aligned}
$$

For the first inequality use $(1-q)^{n-s}\ge(1-p)^{n-s}$, then $p^s-q^s\le s(p-q)p^{s-1}$ and sum by the binomial identity. The residual rule finishes the proof. In particular for $k=2$ the increment is $4^{-N}/(2N)$ with the same four Alice choices and four first Bob choices for every $N$.

## Scope

The operational simulation depends on the entire Bob strategy for his external input. It does not produce a common sequential instrument. In the fixed-alphabet example $p$ approaches the exact quantum threshold as $N$ increases. At the limit the behavior has a time-ordered quantum realization. Compactness applied to these witnesses therefore does not separate OpQuant from TOQuant. The noisy examples instead increase the alphabet. Neither step establishes the existence or nonexistence of an all-copy counterexample.
