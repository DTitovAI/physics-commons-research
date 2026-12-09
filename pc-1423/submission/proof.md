# Exact reusable catalysts preserve optimal heralded single-qubit fidelity

Denis Titov, independent researcher. December 9, 2026. Mathematical submission for [Physics Commons PC-1423](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1423).

## Statement

Fix any finite-qubit resource state $\rho$ and any pure single-qubit target $T$. Use Clifford unitaries, stabilizer ancillas, Pauli measurements with classical feed-forward, discarding, and postselection on any event of positive probability. Let $s$ be the supremum of $\operatorname{tr}(T\tau)$ over all single-qubit outputs $\tau$ attainable with any finite number of copies of $\rho$ and any such successful event. For a pure target this convention is squared fidelity.

Supply an additional state $\eta$ on a fixed finite register of dimension $d$. On each recorded branch of positive probability require the supplied register to be returned in state $\eta$, in product with the remaining output. **The same supremum $s$ is obtained.** In particular, if the unaided fidelity is bounded below one for each fixed pure nonstabilizer target, exact catalytic activation as defined in PC-1423 is impossible. The claim includes success probabilities tending to zero.

## 1. A finite stabilizer test detects any strict fidelity improvement

Suppose one finite catalytic protocol on $k$ copies has success probability $p>0$ and output $\sigma$ of fidelity $f>s$. Write $T=(I+r\cdot P)/2$, where $P=(X,Y,Z)$, and let $b_\tau$ be the Bloch vector of $\tau$. For every ordinary reachable $\tau$,

$$
r\cdot (b_\sigma-b_\tau)\ \geq\ 2(f-s).
$$

Choose a vector $v$ with dyadic rational coordinates such that $\|v-r/4\|_2<(f-s)/8$ and $\|v\|_1\leq 1$. Such vectors exist because $\|r/4\|_1\leq\sqrt3/4<1$. Define a binary test as follows. With probability $|v_j|$, measure Pauli $P_j$ and pass for outcome $\operatorname{sign}(v_j)$. With the remaining probability, pass on a fair coin. Zero-weight choices can be omitted. Every choice uses finitely many fair bits, obtained by measuring fresh stabilizer qubits. Its pass probability on any state $\tau$ is

$$
q(\tau)=\tfrac12(1+v\cdot b_\tau).
$$

Set $a=q(\sigma)$ and $b=\sup_\tau q(\tau)$, the latter supremum over ordinary reachable outputs. Since $\|b_\sigma-b_\tau\|_2\leq2$, $q(\sigma)-q(\tau)>(f-s)/8$ uniformly, so $a>b$. Populating a branch or using a classical mixture of equivalent transcripts is an ordinary stabilizer operation. This test therefore remains available after any ordinary classical conditioning.

## 2. Repeat with a deterministic upper bound on the copies

Start a block with the genuine catalyst. Try the protocol on fresh $k$-copy batches until its first success, up to $N$ tries. Discard a failed output and retry with the returned register. If all tries fail, reject. At the first success, measure the binary test on its output. Continue to another block only on a pass. Fresh source copies are independent of the past. Exact return on all failures ensures that each retry again has success probability $p$. Exact product return on success ensures that conditioning on the result of the binary test leaves precisely $\eta$. Thus one block passes with probability $A_N=[1-(1-p)^N]a$; $M$ consecutive blocks pass with probability $A_N^M$. Coarse success or failure labels suffice. Finer unrecorded transcripts are traced out.

This is a finite protocol on at most $kNM$ copies. All copies can be supplied at the start and unused copies discarded. Since $p>0$, choose a finite $N$ such that $A_N>b$.

## 3. Replace the catalyst and compare the same event

Run exactly the same finite circuit, this time with the free state $\Omega=I/d$ instead of $\eta$. It can be prepared by discarding one half of each of a set of Bell pairs. Since $0\leq\eta\leq I$,

$$
\Omega \succeq \eta/d.
$$

The probability of the joint pass event is a positive linear functional of the register's initial density operator: it is the trace of a sum of completely positive branch maps with the independent source states held fixed. Hence

$$
\Pr_\Omega[\text{all }M\text{ blocks pass}]\ \geq\ d^{-1} A_N^M. \tag{1}
$$

Now condition on any reachable prefix of passes in this run. If the current block succeeds within its retry limit, the qubit immediately before its test is an ordinary attainable heralded output of a finite circuit. To see this, run everything from the initial free register through this success flag and discard every output wire except that qubit. The entire prefix and success flag form one permitted postselection. The register carried between blocks may have changed and may be entangled with the output; neither fact adds an external input to the circuit that prepares this conditional qubit. Consequently the conditional probability of passing this block is at most $b$: multiply its flag probability (at most one) by its conditional test probability. If the flag is impossible the bound holds with zero. Induction gives

$$
\Pr_\Omega[\text{all }M\text{ blocks pass}]\ \leq\ b^M. \tag{2}
$$

If $b=0$, (1) and (2) are already inconsistent at $M=1$. Otherwise take any integer $M>\log d/\log(A_N/b)$. Equations (1) and (2) contradict each other. No finite catalytic protocol can yield $f>s$. Conversely an ordinary protocol can leave the extra register idle on every branch, proving equality of the suprema.

Finally, convergence of a sequence of outputs to $T$ implies their squared fidelities tend to one. If $s<1$, some individual member would have $f>s$, which we just ruled out. All amplification parameters in that contradiction are finite and may depend on that member. No uniform lower bound on the heralding probability, distillation rate, or spectral gap of the catalyst was used.

## 4. How many unaided copies suffice?

Let $s_L$ denote the ordinary supremum with at most $L$ source copies. For **every** exact-return protocol using $k$ copies with success probability $p>0$, conditional fidelity $f$, and catalyst dimension $d$, and **every** pair of positive integers $N,M$,

$$
\boxed{\displaystyle
s_{kNM}\ \geq\ d^{-1/M}\big[1-(1-p)^N\big]\,(f+c_T)-c_T,\qquad
c_T=\frac{\|r\|_1-1}{2}.} \tag{3}
$$

To see this, take the ideal test direction $v_*=r/\|r\|_1$. Its pass probability is $q_*(\tau)=(\operatorname{tr}(T\tau)+c_T)/\|r\|_1$. Truncate the three coordinates of $v_*$ towards zero on a dyadic grid to obtain $v_l$; this preserves $\|v_l\|_1\le1$. The corresponding implementable tests satisfy $\sup_\tau|q_l(\tau)-q_*(\tau)|\le\|v_l-v_*\|_2/2\to0$. In (1)–(2) use $a=q_l(\sigma)$ and $b=\sup q_l(\tau)$ over all ordinary outputs from at most $kNM$ copies. Those inequalities used no fidelity-gap assumption. Taking the $M$th root followed by the uniform limit in the test proves (3) for fixed $N,M$.

For an implementable test this proof also identifies a heralding event. Set $A=[1-(1-p)^N]q_l(\sigma)>0$. The product of the conditional block-pass probabilities with free memory is at least $A^M/d$. At least one block therefore has conditional pass probability at least $A/d^{1/M}$. Stop just before its test and herald on passing the previous blocks and obtaining its success flag. This event contains the joint all-pass event in the full circuit and hence occurs with probability at least $A^M/d$. Its conditional qubit has pass probability at least $A/d^{1/M}$, since the test is performed only when its flag occurs. This probability guarantee may be extremely small.

Writing $C=(1+\sqrt3)/2$, inequality (3) gives $f-s_{kNM}\le C[e^{-pN}+(\log d)/M]$. Here $f+c_T\le C$, $1-d^{-1/M}\le(\log d)/M$, and $(1-p)^N\le e^{-pN}$. Thus for $0<\delta<1$ it suffices to take $N=\lceil p^{-1}\log(2C/\delta)\rceil$ and $M=\max(1,\lceil 2C\log(d)/\delta\rceil)$ to obtain $s_{kNM}\ge f-\delta$. This is a finite-copy statement about a supremum; any additional positive tolerance allows an actual finite circuit. It gives no efficient laboratory protocol or uniform lower bound on its success probability.

**Sharper budget using a common pool of trials.** Allow at most $K$ total trials and aim to test the first $M$ successful outputs, $1\le M\le K$. Reuse a failed trial's catalyst until the budget runs out. Write $H_{K,M}(p)=\Pr[\mathrm{Binomial}(K,p)\ge M]$. Then

$$
\boxed{\displaystyle
s_{kK}\ \geq\
\left(\frac{H_{K,M}(p)}{d}\right)^{1/M}(f+c_T)-c_T .} \tag{4}
$$

With the genuine catalyst, each fresh trial has the same independent flag, and the conditional probability that its successful output passes the chosen test is always $a$. The probability of reaching $M$ successes and passing all their tests by trial $K$ is $H_{K,M}(p)\,a^M$. Equivalently, sum the probabilities of the disjoint histories of trial flags ending on the $M$-th success, with its trial index at most $K$. With free memory the probability of the same event is at least $H_{K,M}(p)a^M/d$. It is at most $b^M$: after any prefix of previous passes, herald when the next success is reached within the remaining budget. That conditional qubit is an ordinary output from at most $kK$ source copies; prefix probability zero contributes zero. Taking the root and passing from dyadic tests to $v_*$ proves (4). For any fixed dyadic test, the same stopped-prefix construction guarantees a heralding event of probability at least $H_{K,M}(p)a^M/d$ and a test pass probability on its conditional output of at least $a(H_{K,M}(p)/d)^{1/M}$.

The expected number of Bernoulli trials through the $M$-th success is $M/p$ (a sum of $M$ geometric waiting times). Markov's inequality gives $H_{K,M}(p)\ge1/2$ when $K=\lceil2M/p\rceil$. For $0<\delta<1$, choose $M=\lceil C\log(2d)/\delta\rceil$. Now
$$
s_{kK}\ge f-(f+c_T)\big[1-e^{-\log(2d)/M}\big]\ge f-\delta.
$$
This bound scales as $O(k\log(2d)/(p\delta))$ source copies per circuit attempt. It does not bound expected copies until the ordinary circuit succeeds.

## Scope and comparisons

The resource counted here is the number of freely available copies of a fixed source, with no upper bound on that number. The theorem leaves open advantages in copy complexity and success probability at a fixed budget. Approximate return, a catalyst consumed on failure, or a success output correlated with its catalyst changes the repeatability argument.

Campbell and Browne studied limits on finite-copy distillation; Campbell exhibited catalytic magic transformations in different conversion tasks. Kitzinger, Eisert and Kunjwal constructed genuinely bound multiqubit magic without assistance. The present implication applies to any source satisfying the operational definition. [Campbell and Browne](https://arxiv.org/abs/0908.0836) · [Campbell](https://arxiv.org/abs/1010.0104) · [Kitzinger, Eisert and Kunjwal](https://arxiv.org/abs/2611.34872)

**Closest prior theorem.** Ao, Philip and Streltsov's Theorem 1 (November 4, 2026) includes stabilizer resource theories and derives marginal asymptotic conversion from correlated catalytic conversion. The qualitative answer to PC-1423 follows from that theorem. Indeed, truncate retries at $N$ on $kN$ inputs and output a fixed free qubit $\xi$ if all trials fail. This implements a deterministic exact-product catalytic conversion to $\tau_N=[1-(1-p)^N]\sigma+(1-p)^N\xi$. Apply their theorem with the $kN$-copy block as a single input and discard all but one marginal of the ordinary conversion. The resulting unaided output approaches $\tau_N$; sending $N$ to infinity recovers the catalytic fidelity. Their convention allows arbitrary classical stochastic processing. For a finite output circuit its finitely many classical transition probabilities can be approximated with fair-bit dyadic sampling to arbitrary accuracy, which preserves the supremum. Their proof already uses a full-rank free memory and repeated free measurements. We give a direct proof with just one binary test and the explicit finite-copy and event-probability estimates above. We claim no priority for the general qualitative implication. [Ao, Philip and Streltsov, Theorem 1 and Proposition 1](https://arxiv.org/html/2611.06573v1)

Yu Luo proves catalytic fidelity bounds for explicit odd-prime-dimensional states under a marginal-return condition allowing correlations. Lami, Regula and Streltsov study the PPT entanglement setting. Zang, Chen, Chitambar, Suchara and Zhong use repeated exact catalyst return in their proof of Lemma 5 for separable entanglement purification on promised inputs. That amplification principle has a precedent. The argument above uses bounded failure retries for a fixed source, a physically implementable separating Pauli test, and postselection on its recorded prefixes to prove the qubit claim. [Luo](https://arxiv.org/abs/2611.41046) · [Lami, Regula and Streltsov](https://arxiv.org/abs/2305.03489) · [Zang et al., Section V and Appendix F](https://arxiv.org/html/2612.06288v1#S5)

## Arithmetic check

For a stabilizer source and target $r=(3/5,4/5,0)$, $s=9/10$ because the largest overlap occurs at the $+Y$ stabilizer state. Taking $v=(3/8,4/8,0)$ gives $q(\tau)=3/16+(5/8)\operatorname{tr}(T\tau)$. A hypothetical $f=19/20$ would give $a=25/32$ against $b=3/4$. Even with $p=1/100$ and $d=16$, $N=600$ and $M=80$ suffice for the contradiction since $(997/960)^{80}>16$. The accompanying Python program verifies these inequalities over rational numbers and checks (1)'s single-register order inequality on a finite grid of qubit states and effects. The proof above supplies the general argument.

Equation (4) already contradicts $s=9/10$ with $K=16000$, $M=80$ and the same $p,d$, since $H_{16000,80}(1/100)\ge1/2$ and $(23/22)^{80}>32$. The verifier also recomputes small binomial tails by enumerating trial flags and summing stopped histories independently.
