# Near-maximal distance from time-ordered locality at any finite copy budget

Denis Titov · Independent researcher · [PC-4369](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4369)

## 1. Result and quantifiers

Let $\mathcal L_N$ denote the sequential behaviors that give ordinary Bell-local distributions under all the protocols of PC-4369 on at most $N$ independent copies. Allow communication and conditioning during preparation and local adaptive interleaving afterwards. Write $d(P,Q)$ for the maximum over joint input histories of the total variation distance of the corresponding joint output laws, with total variation normalized to lie in $[0,1]$. Compare $P$ only with time-ordered local behaviors on its own alphabets.

**Theorem.** For every positive integer $N$,
$$
  \sup_{\text{finite alphabets},\,P\in\mathcal L_N}
    \ \inf_{Q\in\mathrm{TOLoc}} d(P,Q)=1
$$
already with one measurement on Alice and two on Bob. For every integer $h\ge2$ we get a distance of at least $1-3/(4h)$. For fixed $h$ the numbers of Alice outputs, Bob first inputs and Bob second outputs can be fixed. The numbers of Alice inputs and Bob second inputs can be $O_h(N\log(N+1))$. Bob's first output alphabet is large.

This rules out even a copy bound depending only on a promised positive distance below one, uniformly over alphabets. It leaves open [Gallego et al.](https://arxiv.org/abs/1308.0477), Open Problem 1. We do not exhibit **one** finite behavior outside TOLoc passing tests for every $N$.

[My earlier #3062](https://github.com/OpenRSI-Foundation/physics-commons/issues/3062) ruled out an exact cutoff within a fixed small alphabet. [Zhang and Cui, #3280](https://github.com/OpenRSI-Foundation/physics-commons/issues/3280), Theorem 1 and (3), obtained distance $1/[16(N-1)]$ for their two-coordinate example at $N\ge2$. We retain the reduction to a common Alice table and the distinction between a successful first response and the single query that follows. We change the first response to a random index in a public list. The point is to approximate all relevant continuation **values**, while simulating the Bell distributions **exactly**. This is a different alphabet regime from those fixed-alphabet estimates.

## 2. Construction

Use $[k]=\{1,\ldots,k\}$ and addition modulo $q$. Set
$$
 m=16h,\qquad q=m^2,\qquad p=1-\frac1{4h}.
$$
A word $W$ has $k$ letters in $\Sigma=\{0\}\times\mathbb Z_q^{m-1}$. A uniform word has independent uniform letters. Write $W_i(b)$ for component $b$ of letter $i$. For each $y\in[D]$ fix a public list of $L$ words $W^{y,l}$, allowing repetitions.

Alice chooses $(i,b)\in[k]\times[m]$ and gets $a\in\mathbb Z_q$. Bob enters $y$ and receives either failure (probability $1-p$) or an index $l\in[L]$ (probability $p/L$ each). Bob then queries $j\in[k]$ and gets $z\in\mathbb Z_q$.

* On failure $z=0$ and $a$ is uniform.
* On success write $W=W^{y,l}$. The symbol $z$ is uniform. If $i=j$ set $a=z+W_j(b)$. Otherwise $a$ is independently uniform.

These are joint conditional laws. The first response and Alice's output have a joint law independent of $j$, and neither side signals to the other. Once a successful first response is fixed, the remaining behavior is local using independent uniform masks $U_i$ with $a=U_i+W_i(b)$ and $z=U_j$.

## 3. Separating the time-ordered models

Take
$$
 r=128h^2(m\lceil\log_2 q\rceil+1),\quad D=4hr,\quad
 L=2^{\lfloor k/(64h^2)\rfloor}.
$$
Choose all list entries independently as uniform words. For any deterministic Alice table $A$ define
$$
  S(A,W)=\frac1k\sum_{j=1}^k\max_z
             \frac{\#\{b:A_{jb}=z+W_j(b)\}}{m}.
$$
For one coordinate the expectation is at most $1/m+(m-1)/(2q)<1/(8h)$. Indeed the largest multiplicity is at most one plus the number of colliding pairs among $A_{jb}-W_j(b)$, and each pair collides with probability $1/q$, including pairs involving the fixed first component. By Hoeffding's inequality,
$$
 \Pr(S(A,W)>1/(4h))\le \exp(-k/(32h^2)).
$$
Call a list bad for $A$ if any entry exceeds this threshold. The probability that some $A$ has at least $r$ bad lists is at most
$$
 q^{mk}\binom{D}{r}\big(L\exp(-k/(32h^2))\big)^r
 \ \le\ 2^{mk\lceil\log_2 q\rceil+D-rk/(64h^2)}.             \tag{1}
$$
This tends to zero as $k$ grows.

Test on uniform independent $y,j,b$ with $i=j$. Score one for success and $a=z+W^{y,l}_j(b)$, zero otherwise. This is a linear test of the sequential array. A time-ordered local model can be refined into deterministic tables using independent coins absorbed in the hidden variable. For fixed hidden variable the first output can depend on $y$, but must be chosen before $j$. The second symbol can depend on $j$ but cannot use $b$. Thus, outside the bad event in (1), the mean score is at most $1/(4h)+r/D=1/(2h)$. The constructed behavior scores $p$. The difference of event probabilities averaged over inputs is bounded by $d$ and gives the claimed gap. This test uses the causal restriction on the first output. An ordinary local model for an entire Bob transcript need not satisfy that restriction.

## 4. Reduction of arbitrary protocols

Condition on a complete preparation transcript, including the random seeds used to make choices, before the external settings are drawn. Along this path each chosen input is fixed, and the conditioning on boxes factors into one prefix condition per copy. Untouched copies are still independent with their original law. If Alice has been used, only a one-party continuation remains. If Bob's first measurement has been used, use the conditional local implementation of Section 2, conditioning further on any measured outputs. These simulations can be sampled in advance with independent local or shared seeds and wired adaptively. Mixing over preparations also preserves locality. Thus it suffices to handle $1\le n\le N$ untouched copies, fixing the other seeds, with the zero-copy case immediate.

Fix a deterministic Bob policy for a given external input. Pad unused calls and stopped branches locally to complete the two calls on every copy. The policy can choose any pending query or any unopened copy and its first input, depending on every previous local answer. Separate leaf records keep all outputs. For fixed Alice settings on the $n$ copies, a leaf has probability $\pi$ obtained by drawing the first replies independently with the indicated law and the successful queried symbols independently uniformly at the moment of query. Given the leaf, Alice's answers have the product law of Section 2. These facts follow by multiplying along a path with all choices fixed.

Use a label $*$ for failure and $(j,W_j,z)$ for success, one per copy. For the vector $d$ of labels there are at most
$$
       M_n=(1+kq^m)^n
$$
possibilities. This includes the silent vector of all failures. The labels determine the required conditional Alice marginals for **every vector of settings**, including their joint probabilities across copies. The list index itself need not be a label. For fixed Alice settings her unconditional answers are uniform product, also under adaptive Bob policies. For instance, start by drawing those answers independently uniformly. Bob's first responses have the original law and a successful symbol, conditional on the Alice answer of its copy, is forced at a matching index and uniform elsewhere. This is a normalized causal process for Bob at those fixed settings and gives exactly the same joint probabilities.

A common prior $\mu$ for Alice will be the uniform law of all $nmk$ table entries in $\mathbb Z_q$. For each Bob policy we will jointly sample its leaf and these tables with marginal $\mu$ and the indicated Alice probabilities on every leaf. This suffices for a Bell model. Use the same prior for every external input and let Bob draw his record conditional on the tables. Alice reads her tables. Any adaptive Alice path tests exactly one vector of settings and outcomes on the used copies, with unused entries summed out. Local processing and ignoring padded answers give the desired output law. This construction never gives Bob access to Alice's settings.

## 5. A finite separation criterion

For each nonsilent label vector $d$ let $C_d$ be the compact convex set of table laws with the required marginals of Section 4. For each nonnegative table price $g$ with $\mathbb E_\mu g=1$ set
$$
       H_g(d)=\min_{\nu\in C_d}\mathbb E_\nu g,\qquad
       H_g(*,\ldots,*)=0.
$$
Conditioning $\mu$ on all $m$ required entries at the queried coordinate of each successful copy provides an element of $C_d$. With $s$ successes its density is at most $q^{ms}$. Thus $0\le H_g\le B_n=q^{mn}$. Zero cost for silence is a convention, since that leaf will receive the residual mass.

It is sufficient that for every such $g$,
$$
                     \sum_{\text{leaves }e}\pi_e H_g(d_e)\le1. \tag{2}
$$
Indeed choose one law from each nonsilent $C_{d_e}$, multiply by $\pi_e$, sum and add any nonnegative measure. This defines a closed convex set (compact sum plus closed orthant). If $\mu$ is outside it, strict separation gives a linear functional smaller at $\mu$ than its infimum on that set. Its coefficients must be nonnegative, and their $\mu$-mean is positive by full support. Normalization contradicts (2). Hence the nonsilent laws can be packed below $\mu$. Give the residual to the unique silent leaf, of probability $(1-p)^n$ since failure has a single output at both steps. Its required marginals hold by subtraction from the unconditional uniform product law. This proves the criterion using exact finite-dimensional inequalities.

## 6. Revealing independent words in advance

Let $F$ be any $[0,1]$-valued reward on the label vectors. We compare the Bob process of Section 4 with the following game. Already finished copies keep their labels. Pending successes keep their full known words and await a symbol query. For all unopened copies draw independent flags with success probability $p$ and independent **uniform full words** on success. Reveal them all at once, without any first-input choice. All failures are marked $*$. Only now allow an optimal adaptive order and coordinate choice for each pending query, including those just revealed, returning fresh uniform symbols. All successes must be queried exactly once. Let $V$ denote the optimal expected reward from this rule, taking the expectation over the newly revealed data. It depends on the present history but ignores irrelevant indices and coin records.

Choose the tolerance
$$
         \delta=\frac{(1-p)^N}{2Nq^{mN}} .
$$
We need a uniform property of every list. Fix $n\le N$, one marked site pending with word $W$, and for each other site fix either a final label or a pending word. Write $\Phi(W)$ for the optimal expected reward given all these data with just symbol queries left. Require
$$
 \left|\frac1L\sum_{l=1}^L\Phi(W^{y,l})-
                       \mathbb E_{\text{uniform }W}\Phi(W)\right|
         \le\delta .                                           \tag{3}
$$
This is to hold for every choice above and every $F$. In particular it allows the choice of the next site to depend on the full $W$.

For each site configuration the function $\Phi$ is fixed by $F$, since only choices of sites and coordinates and independent uniform symbol draws remain. Extra data on previous choices cannot increase this maximum. Changing $F$ by $\alpha$ in sup norm changes $\Phi$ by at most $\alpha$ pointwise, by taking maxima of expectations. Use a grid of mesh at most $\delta/4$ on each terminal reward, with at most $1+\lceil4/\delta\rceil$ levels. Applying Hoeffding with tolerance $\delta/2$ on the grid and using the Lipschitz bound twice, the probability that (3) fails anywhere is at most
$$
 2D\sum_{n=1}^N n
 (2+kq^m+q^{(m-1)k})^n
 (1+\lceil4/\delta\rceil)^{M_n}\exp(-L\delta^2/2).              \tag{4}
$$
The first power overcounts contexts including the other full words. No union bound over policies on list indices is needed. Even if $F$ is later chosen using the lists, the event (3) holds simultaneously. For fixed $N,h$ the logarithm of the prefactor grows at most polynomially in $k$, whereas $L$ grows exponentially. In conjunction with (1), some lists therefore have both desired properties.

For the size claim take $k=\lceil C_h N\log_2(N+1)\rceil$. The logarithm of the prefactor in (4) is bounded by
$$
 \log(2DN^2)+N\log(2+kq^m+q^{(m-1)k})+
       (1+kq^m)^N\log(1+\lceil4/\delta\rceil).
$$
Its base-two logarithm is at most $N\log_2 k+O_h(N+\log(k+1))$. In contrast $\log_2(L\delta^2/2)=k/(64h^2)-O_h(N+\log(N+1))$. Take $C_h>64h^2$ sufficiently large and enlarge it for the finitely many small budgets, since both failure bounds tend to zero for each fixed budget.

**Adaptive comparison.** At any history with $u$ unopened copies the actual conditional expected reward for any continuation policy is at most $V+u\delta$. Induct on the number of remaining calls. The terminal claim holds by definition. Failure's dummy second call can be suppressed.

* When the next call queries a pending success, the bound on the expected next $V$ is the present $V$. The game can reveal future data, ignore them for that choice and then optimize using them. The fresh symbol is independent of those data.
* When the next call opens a copy with a chosen $y$, the next $V$ uses free independent data for **all other unopened copies**. Average first with those data fixed, which is permitted since their distribution is independent of this first reply. On failure the two games coincide at this step. On success the next optimal value, after these other data are revealed, is exactly a function $\Phi(W)$ in (3). Hence averaging the reply using the chosen list costs at most $\delta$ compared with a uniform full word. The uniform-word average, including the unchanged failure branch and averaging the other data, gives the present $V$. There is one fewer unopened copy.

This completes the induction. In particular, multiplying approximation errors over individual leaves, or assuming a common query order, is unnecessary.

## 7. Paying the error with the silent branch

Apply Section 6 to $F=H_g/B_n$. At the root the game with uniform words has value at most
$$
                     V_{\rm root}\le\frac{1-(1-p)^n}{B_n}.
$$
To prove this for any optimal rule, draw the Alice tables from $\mu$. On each copy write
$$
               U_i=A_{i1},\qquad W_i(b)=A_{ib}-U_i .
$$
This is a bijective decomposition into uniform independent masks and uniform full words. Draw flags independently of all tables. Reveal flags and success words as specified, keeping masks hidden. For query $j$ return $U_j$ from that copy. The observed symbols have exactly the required fresh uniform law. Conditional on the entire observation and query path, all unqueried masks remain independent uniform. In particular for an unqueried coordinate even a known letter leaves any **one** Alice answer uniform. For the queried coordinate all entries are correct. Thus on a nonsilent path the conditional table law belongs to $C_d$. The minimum price is at most its conditional expected price. On silence the price charged is zero, saving exactly $\mathbb E[g\,{\bf1}_{\rm silent}]=(1-p)^n$, since the flags are independent of the tables. This proves the bound.

Returning to the actual list policy gives
$$
    \mathbb E H_g(d)\le1-(1-p)^n+nB_n\delta
          \le 1-\tfrac12(1-p)^n.
$$
Consequently (2) holds for every policy and price. The common prior gives exact ordinary locality for all the required tests. Together with Section 3 and $d\le1$ this proves the theorem.

For example $N=h=100$ gives distance at least $0.9925$. The accompanying integer check gives a sufficient finite $k$ by bounding (1) and (4), without generating the enormous lists. The families depend on the budget. The positive allowance for errors used here tends to zero as the budget grows, and the argument gives no uniform control for a fixed list.
