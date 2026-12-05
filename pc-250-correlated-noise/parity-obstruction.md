# Exact limitation of noisy parities in the BB84 wiretap channel

Denis Titov (DTitovAI), independent researcher, with OpenAI Codex (GPT-6).

In the binary symmetric / binary pure-state channel associated with ideal BB84, compare two equally likely binary codewords using their classical and quantum square-root affinities. Among all noisy parity encoders of any finite length and any amplitude, the exact boundary for a strict advantage is the one-coordinate cubic threshold, $q_*=0.13115101070766\ldots$. The same threshold governs the sign of the optimal *quadratic* advantage for every small perturbation about the uniform word distribution, even allowing arbitrary correlations within the perturbation. These results explain a limitation of local searches at a uniform base. The shared-bias construction in the main article uses a different, correlated base distribution and reaches $0.1339745962\ldots$. [Achievability](proof.md) · [Earlier cubic lower bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/228)

## The quadratic comparison

Coordinate $i$ has Bob sign gain $a_i=1-2q_{b,i}$ and Eve phase probability $0<p_i<1/2$. Eve receives the pure state $\sqrt{1-p_i}|0\rangle+(-1)^{x_i}\sqrt{p_i}|1\rangle$. Put $b_i=2\sqrt{p_i(1-p_i)}$ and $h_i=\frac14\log[(1-p_i)/p_i]$. Let Alice use the two distributions $2^{-m}(1\pm t f(x))$, with real, mean-zero $f$ and $|tf|\le1$. Write $\widehat f(S)=2^{-m}\sum_x f(x)(-1)^{\sum_{i\in S}x_i}$. Let $C_B=\sum_y\sqrt{B_+(y)B_-(y)}$ and $C_E=\operatorname{Tr}\sqrt{E_+}\sqrt{E_-}$. For each fixed $m$ and $f$ as $t\to0$,
$$
1-C_B=\tfrac12t^2\sum_S\widehat f(S)^2 A_S+O(t^4),\qquad
1-C_E=\tfrac12t^2\sum_S\widehat f(S)^2 E_S+O(t^4),
$$
where
$$
A_S=\prod_{i\in S}a_i^2,\qquad
E_S=\left(\prod_{i\in S}b_i\right)
\mathbb E\,\operatorname{sech}^2\left(\sum_{i\in S}h_i\varepsilon_i\right)
\ \ge\ \prod_{i\in S}\frac{2b_i^2}{1+b_i}.
$$
The $\varepsilon_i$ are independent fair signs. Consequently there is a positive quadratic coefficient for $C_E-C_B$ for some $m,f$ precisely when an available coordinate has $a_i^2>2b_i^2/(1+b_i)$. One coordinate suffices in the forward direction.

Bob's noise acts diagonally on the Walsh basis. Expanding the classical square root and using Parseval proves the first formula. Put $w_z=\prod_i p_i^{z_i}(1-p_i)^{1-z_i}$. Eve's reference density is $\sigma=\operatorname{diag}w_z$. The half-difference divided by $t$ has entries $D_{zz'}=\sqrt{w_zw_{z'}}\,\widehat f(z\oplus z')$. The square-root derivative at $\sigma$ has entries $D_{zz'}/(\sqrt{w_z}+\sqrt{w_{z'}})$, by differentiating the square of the positive root. Since $1-C_E=\tfrac12\|\sqrt{\sigma+tD}-\sqrt{\sigma-tD}\|_2^2$, analytic expansion about the positive definite reference gives the stated coefficient. In a fixed subset $S=z\oplus z'$ the untouched coordinates sum out. The identity
$$
\frac{4uv}{(\sqrt u+\sqrt v)^2}=\sqrt{uv}\,\operatorname{sech}^2\big(\tfrac14\log(u/v)\big)
$$
gives the expectation. Conditional averaging over the last sign yields
$$
\frac{\operatorname{sech}^2(x+h)+\operatorname{sech}^2(x-h)}2
=\operatorname{sech}^2x\,\operatorname{sech}^2h\,
\frac{(1+s)^{-2}+(1-s)^{-2}}2
\ \ge\ \operatorname{sech}^2x\,\operatorname{sech}^2h,\quad s=\tanh x\tanh h .
$$
Iterate and use $b_i\operatorname{sech}^2h_i=2b_i^2/(1+b_i)$. This proves the comparison for arbitrary finite dimension with no truncation of $f$.

## One parity at every amplitude

Now take $f(x)=(-1)^{\sum_{i\in S}x_i}$ for any nonempty subset $S$. Given this sign Alice samples a uniform word with the requested possibly randomized parity. Bob's exact affinity is $\sqrt{1-A_St^2}$. Eve's matrix splits into pairs $\{z,z\oplus S\}$. In a pair set $u=w_z,v=w_{z\oplus S}$, weight $\lambda=u+v$, and $\beta=2\sqrt{uv}/(u+v)$. The two normalized qubits have equal diagonal and opposite off-diagonal entries $\pm t\beta/2$. This block representation for pure-state parity encoding goes back to Bennett, Mor and Smolin. [Bennett, Mor and Smolin](https://arxiv.org/abs/quant-ph/9604040)

Directly taking the positive square root of a two-by-two density matrix gives its conditional affinity
$$
c_\beta(t)=1-\frac{\beta^2t^2}{1+\beta\sqrt{1-t^2}}
\ \le\ \sqrt{1-\gamma_\beta^2t^2},\qquad
\gamma_\beta^2=\frac{2\beta^2}{1+\beta}.
$$
To check the inequality, put $v_0=\sqrt{1-t^2}$ and rationalize the right-hand deficit. The required inequality reduces to
$\sqrt{1-\gamma_\beta^2t^2}\ge(1-\beta+2\beta v_0)/(1+\beta)$.
Both sides are nonnegative. After squaring and multiplying by $(1+\beta)^2$, the difference is
$2\beta(1-\beta)(1-v_0)(2+\beta+\beta v_0)\ge0$.
Averaging over the pairs and using the concavity of the scalar square root proves
$$
 C_E(t)\le\sqrt{1-E_St^2},\qquad
 \sum_{\{z,z\oplus S\}}\lambda\gamma_\beta^2=E_S .
$$
The equality for $E_S$ follows either by the preceding quadratic expansion, or by summing $4uv/(\sqrt u+\sqrt v)^2$ over both orientations. Thus if every coordinate in $S$ satisfies $a_i^2\le2b_i^2/(1+b_i)$, then $C_E(t)\le C_B(t)$ for **every** amplitude $|t|\le1$. Products of independent such parity encoders obey the same ordering by multiplicativity.

For symmetric BB84, $p_i=q_{b,i}=q$ and $a^2=1-b^2$. The one-coordinate crossover is $1+b-3b^2-b^3=0$ with $0<b<1$. The inequality is strict in the favorable direction for sufficiently small nonzero $t$ when $q<q_*$. At $q=q_*$ and nonzero $t$, at least one pair (all zeroes on $S$) has $0<\beta<1$, making the unconditional upper bound strict. The same strict unfavorable ordering holds for $q_*<q<1/2$. This proves the claimed threshold for the entire noisy-parity family.

There is also an operational consequence for repeated copies of a **fixed** noisy parity. The two hypotheses on each side are interchanged by an involution, so their Chernoff coefficient is the affinity at order $1/2$. If $C_E<C_B$, the optimal error for Eve decays exponentially faster than Bob's. The conditional von Neumann entropy for either output lies between $-\log_2(1-P_{\rm e})$ and $h_2(P_{\rm e})$, by guessing min-entropy and Fano after optimal measurement. Both bounds have the same exponential rate as the optimal error. Therefore the unmodified logical-bit entropy difference becomes negative for sufficiently many outer repetitions of a fixed nonzero noisy parity at or above $q_*$ and below $1/2$. More general block preprocessing and correlated reference ensembles are outside this converse. [Quantum Chernoff](https://arxiv.org/abs/quant-ph/0610027) · [Converse exponent](https://arxiv.org/abs/quant-ph/0607216) · [Conditional min-entropy](https://arxiv.org/abs/0807.1338)

Bennett, Mor and Smolin studied accessible information and parity discrimination. Tikku, Berta and Renes studied private capacities for the hybrid binary wiretap channel. Hayashi and Salek treated general translated correlated preprocessing. The contributions of this note are the weighted Fourier comparison, its one-coordinate product lower bound and the all-amplitude parity inequality with their exact crossover. [Tikku, Berta and Renes](https://arxiv.org/abs/2002.06580) · [Hayashi and Salek](https://arxiv.org/abs/2610.03580)
