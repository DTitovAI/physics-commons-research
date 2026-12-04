# A one-way BB84 noisy-repetition bound of 13.115101… percent

Denis Titov, with derivation and calculations assisted by OpenAI Codex (GPT-6).

**Claim for review.** For ideal single-qubit BB84 with symmetric error probability $q$, the supremum of errors permitting a positive one-way asymptotic secret-key rate is at least

$$q_*=\frac{1-\sqrt{1-b_*^2}}2,\qquad 1+b_*-3b_*^2-b_*^3=0,\quad 0<b_*<1.$$

Numerically $0.13115101070766<q_*<0.13115101070767$. For each fixed $0<q<q_*$ a single round of noisy repetition with a fixed trusted flip probability has positive rate for all sufficiently large even block sizes. The exact unrestricted threshold and the rate at the endpoint remain open.

## Reduction to binary discrimination

Use the one-way protocol of Smith, Renes and Smolin. Alice applies independent trusted flips with probability $\eta$, retains the first noisy bit $U$ of each $m$-bit block, and announces its $m-1$ relative parities. Public parity knowledge permits each known flip to be undone in Bob's observation and by a unitary in Eve's ensemble. In the worst case compatible with the two observed BB84 errors the bit and phase errors are independent. This last reduction and the one-way rate expression are inherited from the original security proof. In the notation below $mr_m=H(U|E^m)-H(U|B^m)$ is its achievable entropy difference per block. Conditional entropies use bits. [Smith, Renes and Smolin](https://arxiv.org/abs/quant-ph/0607018) · [Kern and Renes, Eqs. (12), (17)–(19)](https://arxiv.org/abs/0712.1494)

Set $a=1-2q$, $b=2\sqrt{q(1-q)}$, $t=1-2\eta$, so $a^2+b^2=1$. For equally likely $U=\pm$, Bob gets $m$ independent binary observations, with crossover probability $(1-at)/2$. Eve gets $\rho_\pm^{\otimes m}$ where

$$\rho_\pm=\tfrac12(I+aZ\pm btX).$$

Let $c_B=\sqrt{1-a^2t^2}$ be the classical affinity, and let $c_E=\operatorname{Tr}\sqrt{\rho_+}\sqrt{\rho_-}$. The square root formula for a trace-one positive two-by-two matrix,
$\sqrt{\rho}=(\rho+\sqrt{\det\rho}\,I)/\sqrt{1+2\sqrt{\det\rho}}$, gives

$$c_E=1-\frac{b^2t^2}{1+b\sqrt{1-t^2}}.$$

The two states are exchanged by $Z$, so the log-convex Chernoff overlap is minimized at its symmetry point $1/2$. The following finite bounds also give a direct proof using only the displayed affinities. [Audenaert et al.](https://arxiv.org/abs/quant-ph/0610027) · [Nussbaum and Szkoła](https://arxiv.org/abs/quant-ph/0607216)

## A finite lower bound for Eve's guessing error

For even $m$, let $P_E$ be the minimum average error probability for distinguishing the two product states under equal priors. We claim

$$P_E\ge \frac{c_E^m}{4(m+1)}.$$

Write $|\mathbf i\rangle$ and $|\mathbf j'\rangle$ for the two product eigenbases and $\lambda_{\mathbf i},\lambda_{\mathbf j}$ for their eigenvalues. Single-copy eigenvalues agree, with eigenvectors matched by $Z$. Define

$$M=\sum_{\mathbf i,\mathbf j}\min(\lambda_{\mathbf i},\lambda_{\mathbf j})
    |\langle\mathbf i|\mathbf j'\rangle|^2.$$

Let $T$ be the optimal projector deciding the plus state. Insert $I=T+(I-T)$ inside the overlap. Bound the squared modulus of the sum by twice the sum of squared moduli. In the $T$ term bound the minimum by $\lambda_{\mathbf j}$ and sum the unprimed basis. In the $I-T$ term use $\lambda_{\mathbf i}$ and sum the primed basis. The result is
$M\le2\operatorname{Tr}(T\rho_-^{\otimes m})+2\operatorname{Tr}((I-T)\rho_+^{\otimes m})=4P_E$.

For the converse bound on $M$, choose the single-copy pair $(i,j)$ with probability $\sqrt{\lambda_i\lambda_j}|\langle i|j'\rangle|^2/c_E$. This is normalized by the trace defining $c_E$. Its law is symmetric under interchange of the indices because the change of eigenbasis is $Z=Z^\dagger$. Take $m$ independent pairs. Mark the plus eigenvalue in each index, and define the increment as the difference of those two indicators. Each increment has a symmetric law on $\{-1,0,1\}$. If the total is zero then $\lambda_{\mathbf i}=\lambda_{\mathbf j}$, so the minimum equals the geometric mean. The sum of $m/2$ increments has a symmetric law $(p_s)$ on at most $m+1$ sites. Two independent halves sum to zero with probability $\sum_s p_s^2\ge1/(m+1)$. Retaining those terms gives $M\ge c_E^m/(m+1)$, proving the claim.

For a classical bit conditioned on quantum side information the von Neumann conditional entropy is at least the conditional min-entropy. Thus $H(U|E^m)\ge-\log_2(1-P_E)\ge P_E/\ln2$. For Bob, the elementary likelihood test satisfies $P_B\le c_B^m/2$ since $\min(x,y)\le\sqrt{xy}$. Fano's inequality and $h_2(x)\le x(1-\ln x)/\ln2$ give

$$H(U|B^m)\le \frac{c_B^m}{2\ln 2}(1+\ln2-m\ln c_B).$$

It follows that $r_m>0$ as soon as

$$m\ln(c_E/c_B)>\ln\!\left(2(m+1)(1+\ln2-m\ln c_B)\right).$$

For $c_E>c_B$ the left side grows linearly in $m$, while the right side grows logarithmically. This also yields numeric witnesses without having to diagonalize matrices of exponentially large dimension. [König, Renner and Schaffner on conditional min-entropy](https://arxiv.org/abs/0807.1338)

## Optimizing the strict exponent inequality

Put $u=\sqrt{1-t^2}$. For $0<t<1$, rationalizing $1-c_B$ shows that the sign of $c_E-c_B$ is the sign of

$$F(u)=a^2(1+bu)-b^2(1+\sqrt{b^2+a^2u^2}).$$

Its derivative is $a^2 b(1-bu/\sqrt{b^2+a^2u^2})>0$ for $0<q<1/2$. Thus some fixed $0<t<1$ works precisely when $F(1)=1+b-3b^2-b^3>0$. This cubic has one positive root by its sign changes, and that root lies between zero and one. Since $b$ increases with $q$, this proves the stated lower bound. The point $u=1$ itself would give $\eta=1/2$ and zero information to both parties. Every strict subthreshold point instead uses $\eta<1/2$. The trivial noiseless case also permits key.

For example, $q=0.131$, $\eta=0.4449$, $m=16{,}777{,}216$ give a log-margin greater than 16 in the finite inequality. At $q=0.13115$, $\eta=0.4955$, $m=549{,}755{,}813{,}888$, the log-margin exceeds 21. These certificates address asymptotic positivity with fixed finite inner codes. Their rates can be extremely small. The accompanying program checks all quoted signs with Arb intervals and cross-checks the guessing-error and entropy inequalities for 27 dense small-block instances. [Verification program](verify.py)

## Relation to existing work

The protocol and its security reduction are due to Smith, Renes and Smolin. Kern and Renes discuss the large-block threshold numerically around 13%. The contribution offered here is the cubic lower bound and an explicit finite-block inequality for this one-way protocol. Quantum Chernoff methods have also been applied to two-way advantage distillation by Stasiuk, Lütkenhaus and Tan. Physics Commons issue 55 already documents $q=0.130$ for a related quantum-capacity benchmark. Our lower bound extends beyond that number and concerns the one-way secret-key question. We found no earlier statement of this cubic for this protocol in the sources searched. [Smith, Renes and Smolin](https://arxiv.org/abs/quant-ph/0607018) · [Kern and Renes, discussion](https://arxiv.org/abs/0712.1494) · [Stasiuk, Lütkenhaus and Tan](https://arxiv.org/abs/2212.06975) · [Earlier Physics Commons entry](https://github.com/OpenRSI-Foundation/physics-commons/issues/55)
