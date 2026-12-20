# Rare heralding and the cost of returning a magic catalyst

Denis Titov · Independent researcher · [Physics Commons PC-1423](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1423)

## 1. Statement

Fix a multiqubit source and a pure nonstabilizer qubit target $T$. Fidelity here means overlap $\operatorname{tr}(T\sigma)$. Write $s<1$ for its supremum over ordinary positive-probability heralded outputs using any finite number of i.i.d. source copies, stabilizer preparations, Cliffords, adaptive Pauli measurements, and discards. In particular the argument applies to any source with the bound-magic property in the question. We do not need to construct such a source.

Supply any state $\eta$ on $m\ge1$ qubits, independent of the source. One finite protocol has a success flag with probability $p>0$ and success-averaged overlap at least $s+\delta$, with $0<\delta\le1-s$. Keep a register $C$ of the same size on every branch. A lost register must be replaced by an actual state. Let $\eta'$ be the unconditional final state of $C$, including failures. If $X$ includes the success flag and all other retained outputs, define

$$
 e=D(\eta',\eta),\qquad
 \epsilon=D(\Omega_{XC},\Omega_X\otimes\eta),\qquad
 D(\rho,\sigma)=\tfrac12\|\rho-\sigma\|_1.
$$

**Theorem.** With $n=\lceil 6m\log(2)/\delta^2\rceil$, every such protocol satisfies

$$
 \epsilon\ \ge\ e\ \ge\ \frac{p\delta}{\sqrt3(n+1)}. \tag{1}
$$

Conversely, at any dyadic $p\in(0,1]$ there is a choice of nonstabilizer catalyst and a circuit producing $T$ exactly on success with

$$
 e=\epsilon=\frac p m(1-2^{-m}). \tag{2}
$$

Thus for a fixed positive fidelity gain, the optimal disturbance in either metric scales as $\Theta_\delta(p/m)$, uniformly even for very rare heralding. This also holds for a required success probability **at least** any real $p>0$ up to one, by rounding it up to a dyadic probability at most $2p$. The upper bound optimizes the supplied catalyst. There is no claim that every catalyst achieves it, or that the constants or dependence on $\delta$ are sharp. The estimates concern averaged return, with no uniform per-branch guarantee in (2).

In particular exact **marginal** return rules out any strict improvement, even with correlations and even when individual branches change the register. This recovers the exact impossibility in the question. The new claim relative to [the earlier submission, issue 378](https://github.com/OpenRSI-Foundation/physics-commons/issues/378) is the quantitative approximate-return result. Related exact no-go results are discussed in [the scope note](review.md).

## 2. Compress the waiting time without conditioning on a rare sequence

Fix all ordinary inputs of one invocation. Let $A$ be the trace-nonincreasing completely positive (CP) map taking the supplied register to its subnormalized state on failure. Let $B$ be the success map retaining the output qubit $Q$ and $C$, and $b=\operatorname{tr}_Q B$. The map $A+b$ preserves trace. Thus

$$
 \eta'=A\eta+b\eta,\qquad \operatorname{tr}b\eta=p,\qquad
 \omega=b\eta/p .
$$

The state $\omega$ below is a comparison input, with no assumption it can be prepared for free.

Make a block of at most $L$ attempts, feeding the failed register into the next attempt with fresh ordinary inputs. Use fresh disjoint source batches for each block as well. At the first success return $Q,C$ and a hit flag. On exhaustion emit a miss flag with fixed free states, replacing the register. Write $R_L$ for this trace-preserving channel and $J$ for injection into its hit sector. Its hit part is $\sum_{j=0}^{L-1} BA^j$ and its miss part on an input $Z$ is a fixed state times $\operatorname{tr}(A^L Z)$. The miss state $M$ below includes the flag.

For $t_L=\operatorname{tr}(BA^L\eta)$ telescoping on the signed matrix $(I-A)\eta$ gives

$$
 R_L((I-A)\eta)=J(B\eta)-J(BA^L\eta)+ t_L M.
$$

Indeed $\operatorname{tr}(A^L\eta-A^{L+1}\eta)=t_L$. The last two terms have orthogonal flag sectors. Also $\sum_{L\ge0}t_L\le1$, even if the chance of never hitting is positive. Since $p\omega=(I-A)\eta+(\eta'-\eta)$, trace-norm contraction on Hermitian differences gives

$$
 D\big(R_L(\omega),J(B\eta/p)\big)\le r_L=(e+t_L)/p . \tag{3}
$$

This argument needs neither a positive $(I-A)\eta$ nor a finite mean waiting time. It avoids charging the return error separately on every failure.

## 3. A score and a dimension budget

Let $u$ be the unit Bloch vector of $T$, $h=\|u\|_1\le\sqrt3$. On a hit choose Pauli axis $i$ with probability $|u_i|/h$ and pass for the sign of $u_i$. For overlap $f$ the pass probability is $q(f)=1/2+(f-1/2)/h$. Score a hit by the pass indicator minus $q(s)$, and a miss by zero. This variable lies in an interval of length one. The random choice is a statistical test. Each fixed sequence of axes uses permitted measurements. Equivalently one can take limits of dyadic mixtures in the inequalities.

Consider $n$ blocks, each with the same finite cap $L$, ignoring past scores in subsequent operations. Always discard $Q$ after the test. Let $S_i$ be the score of block $i$.

* Start with $\omega$. The comparison state $J(B\eta/p)$ gives mean at least $g=\delta/\sqrt3$ and register marginal exactly $\omega$. The unconditioned one-block register channel sends $\omega$ within $r_L$ of itself by (3). By contraction and induction its state entering block $i$ is within $(i-1)r_L$ of $\omega$. The length-one score and (3) therefore give
$$
 \mathbb E_\omega S_i\ge g-i r_L.
$$
Only unconditional marginals enter. The scores need not be independent.
* Start instead with $I/2^m$, a stabilizer mixture. Conditional on any past test history of positive probability and a new hit, the pretest qubit has ordinary attainable overlap at most $s$. Indeed this entire finite prefix, including earlier Pauli outcomes and the hit, is an ordinary allowed postselection. One may refine over previous axis choices, hit times and internal branches, and then take the mixture. The current test axis is chosen independently after the hit. The conditional mean score is at most zero, also when a hit is impossible.

The conditional bounded-variable exponential inequality gives, for $\lambda>0$,

$$
 \mathbb E_{I/2^m}\exp(\lambda\textstyle\sum_i S_i)
 \le \exp(n\lambda^2/8).
$$

For completeness the log moment generating function for a variable of range length one has second derivative equal to its variance under exponential tilting, at most $1/4$. Integrate twice from zero using the conditional mean sign, and iterate conditional expectations.

The exponential expectation is a positive linear functional of the initial state. Since $\omega\le 2^m(I/2^m)$ the cost of substituting $\omega$ is a **single** factor $2^m$ for the entire experiment. Jensen's inequality and optimization in $\lambda$ yield

$$
 g-\frac{n+1}{2}r_L
 \ \le\ \frac1n\mathbb E_\omega\sum_i S_i
 \ \le\ \inf_{\lambda>0}\left(\frac{m\log2}{n\lambda}+\frac{\lambda}{8}\right)
 =\sqrt{\frac{m\log2}{2n}} .
$$

Hold $n$ fixed and let $L\to\infty$. Every comparison circuit was finite. For the stated $n$ the right side is at most $g/2$ and $r_L\to e/p$. This proves (1), including the first inequality by partial trace.

## 4. Realizing the order

Let $F=I/2$ and $\tau_j=T^{\otimes j}\otimes F^{\otimes(m-j)}$. Supply $\eta=m^{-1}\sum_{j=1}^m\tau_j$. Its first qubit is pure $T$, so it cannot be a stabilizer mixture, since single-qubit stabilizer marginals are stabilizer mixtures. The mixture is an input, with no accessible mixing label.

With probability $p$ emit the first qubit, shift the rest and append $F$. These are wire permutations and free state preparation, and dyadic coins are free. The emitted state factors as $T$, and the success register state is $m^{-1}\sum_{j=0}^{m-1}\tau_j$. On failure leave the register unchanged and supply a free output. The success difference from $\eta$ is $(\tau_0-\tau_m)/m$. Since the endpoints are maximally mixed and pure, their trace distance is $1-2^{-m}$. Averaging, or taking the trace norm blockwise with flags, gives (2). This construction consumes the supplied stock slightly and does not distill the ordinary source by itself.
