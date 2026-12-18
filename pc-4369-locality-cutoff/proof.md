# No finite copy cutoff for detecting failure of time-ordered locality

Denis Titov · Independent researcher · PC-4369

**Partial result.** In one fixed setting alphabet, for each $N$ there are sequential correlations without a time-ordered local model that pass every allowed ordinary Bell locality test with up to $N$ independent copies. We also obtain a sharp separation for a restricted class of protocols at unlimited copy number. The all-protocol, all-copy question of Gallego et al., Open Problem 1, remains open here. The family and the two finite-copy simulations are shared with the companion analysis of PC-4370, whose additional obstruction is quantum.

## The experiment

Write $[k]=\{1,\ldots,k\}$, $k\ge2$. Alice has one setting $(i,b)\in[k]\times\{0,1\}$ and one sign output $a$. Bob first enters a word $y\in\{-1,1\}^k$ and receives a success flag $H$. He can subsequently enter $j\in[k]$ and gets a sign $z$. Define $P_{k,p,v}$ for $0\le p,v\le1$ by $\Pr(H=1)=p$ and the branch laws

$$
\Pr(a,z\mid i,b,y,j,H=1)=\frac{1+azv\,{\bf 1}_{i=j}\,y_j^b}{4},
\qquad
\Pr(a,z\mid i,b,y,j,H=0)=\frac{{\bf 1}_{z=1}}2 .
$$

These formulas define the joint law by multiplication even at a zero-probability branch. Alice is fair on both branches. Bob's joint marginal is independent of Alice's setting and the joint law of $a,H$ is independent of $j$. This verifies the prefix constraints. Lowering $v$ from one is a local postprocessing of Bob's successful sign, including when that sign will control later choices. Lowering $p$ is also possible by discarding successes independently and returning the specified dummy sign.

## Sharp time-ordered benchmark

For $v=1$, time-ordered locality holds **exactly** for $p\le q=2^{-k}$. Incorporate all Alice coins in a deterministic table and let $r_i=A(i,0)A(i,1)$. A successful first Bob call on $y$ forces $r_i=y_i$ for every $i$ simultaneously, up to null sets. Indeed, the same first flag must work before any query is known. For query $i$ Bob has to predict both signs $A(i,0)$ and $y_i A(i,1)$ perfectly with a single answer. These constraints use only finitely many alternatives. The events $r=y$ are disjoint over the $2^k$ words. This proves the bound, attained by the independent prior below with success iff $r=y$.

More generally the exact maximum $p$ at visibility $v$ is the following finite program, where $m_d=2^{-k}{k\choose d}$.

$$
\max\ \sum_{d=0}^k t_d,\qquad
0\le t_d\le m_d,\qquad
\sum_{d=0}^k (d-k(1-v))t_d\le0.
$$

To see necessity, take $y$ independent uniform. Conditional on success for $y$, the average correlation of $z$ with the two signs $A(j,0)$ and $y_j A(j,1)$ is $v$. It is bounded above by the conditional probability they agree. Sum over $j$ and average over $y$. The Hamming distance $d$ of $r$ and $y$ has the binomial law before success, hence the joint masses of success and distance obey the program. For sufficiency share independent uniform vectors $r,u$, let $A(i,b)=u_i r_i^b$, and accept at distance $d$ with probability $t_d/m_d$. On success answer $u_j$ at a match and a fresh fair sign otherwise. For each $y,j$ the match fraction is at least $v$ by symmetry. Independent output noise makes the correlation exactly $v$. Off-diagonal correlations vanish, both success marginals are fair, and the failure law holds. An optimizer fills shells starting at distance zero with at most one fractional boundary, since moving mass inward only helps the constraint.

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

## Arbitrarily many copies with restricted feedback

For $v=1$ there is an exact threshold $p=1/2$ for the following family of tests. Bob's next operation, copy, word and query may depend on his input, coins and the flags already seen. They do not use returned second-stage signs. Bob can still use all signs in his reported output and Alice is unrestricted. This condition is imposed after the preparation reduction, with padding chosen independently of unused signs.

For one such deterministic tree every flag set $S$ specifies all choices. In the product space of $r$ vectors let $E_S$ be the rectangle requiring $r_{h,j_h}=y_{h,j_h}$ for $h\in S$, and imposing no constraint elsewhere. The choices in this definition can differ across $S$. For every family $\mathcal F$ of flag sets,

$$
\Pr\left(\bigcup_{S\in\mathcal F}E_S\right)
\ \ge\ \Pr_{T\sim {\rm Bern}(1/2)^n}(\exists S\in\mathcal F,\ S\subseteq T)
\ \ge\ \sum_{S\in\mathcal F}p^{|S|}(1-p)^{n-|S|},\quad p\le1/2 .
$$

Indeed, one copy factor at a time replace all its restricting half-spaces by the same half of that factor. For each fixed choice in the other factors the union section is empty, full from a free factor, or a nonempty union of halves. Its measure cannot increase. The fully aligned measure is the middle expression. The last inequality uses monotonicity of the upward closure under a uniform-random-number coupling, and containment of the family itself in that closure.

Finite max-flow/min-cut now couples $S$ with the uniform $r$ such that $r\in E_S$ and $S$ has the desired product law. Connect the source to each $S$ with its prescribed mass, allow unrestricted flow to tables in $E_S$, and give each table its prior mass as sink capacity. The displayed inequalities are exactly the cut conditions. Draw $S$ conditional on shared $r$ and use the independent masks $u$ for all successful answers. Conditional on $S$ the queried masks are independent fair signs, while masks on all other coordinates stay fresh even after observing those signs. This gives all required joint laws. Independent blocks of such tests may also be concatenated with choices in a new block controlled by the completed local histories, using disjoint fresh copies in a fixed block partition.

Conversely one copy suffices to force $p\le1/2$ for this class. Fix $j$ and offer Bob two external settings with opposite $y_j$, reporting flag and sign. Any ordinary local model has a common deterministic Alice table. Success for either setting forces the corresponding value of its $r_j$, hence the two success probabilities sum to at most one. This proves sharpness.

## Feedback with bounded sets of possible queries

Here is a further all-copy extension. Fix a Bob tree. For each prescribed flag vector $S$, run through **all** possible successful sign histories with these flags. On each successful copy $h$ collect all pairs $(j_h,y_{h,j_h})$ that can be queried on those paths. Suppose no index in this list demands both signs, and that its number of distinct indices is at most $m$ for every $S,h$, where $1\le m\le k$. The lists may change completely with $S$ and the external input.

Then any number of copies is local for $p\le 2^{-m}$, including feedback of second signs into later choices. Require the whole list on $r_h$ simultaneously in $E_S$. Every restricted factor now has measure at least $2^{-m}$. Align each such factor to a fixed set of measure $2^{-m}$, decreasing the union-section measure or keeping it unchanged. Apply the preceding cut proof with parameter $2^{-m}$. Having drawn $S$ conditional on $r$, traverse the tree using $u$ on each successful query. For fixed $S$ any realized path fixes precisely one mask per success. No other mask is read and all requested relative signs hold by construction. This gives the correct path masses and conditional laws. For instance $k=3,m=2,p=1/4$ permits a sign on one successful copy to choose between two queries on the next, with the menu itself chosen using the flag vector. Here the time-ordered threshold is $1/8$.

## Where the proof stops

The fixed-alphabet construction proves for every $N$ a strict inclusion of TOLoc in the set passing all tests with at most $N$ copies. Thus even at this alphabet no finite copy cutoff can characterize TOLoc by such tests. It does not interchange the quantifiers to give one non-TOLoc behavior passing *all* finite tests. If equality in the original problem holds, the copies needed for detection must be unbounded in this one alphabet.

To see the issue with a tempting extension of the rectangle proof, freeze all masks $u$ and compute a coupling separately for each $u$. This can preserve the flag law for each mask vector yet spoil the required leaf moments. Even in one copy at $k=2$, $p=1/4$, $j=1$, choose success when $r_1=y_1$ and $r_2=u_2$. This gives exactly the required flag mass for every $u$ and matches the queried sign. Yet $A(2,1)=+1$ on success. This is a failure of that inference only. For unrestricted trees, the lists may conflict or use all $k$ indices. Simultaneous control of the unqueried masks beyond the stated bounds remains open here.
