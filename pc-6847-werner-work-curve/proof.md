# The exact purified-distance work cost throughout the qutrit Werner–Holevo family

A simulator starts with the input qutrit, a finite maximally mixed register, and at most $w$ pure qubits. It applies an arbitrary joint unitary and discards all but the output qutrit. Extra mixed registers are free. Distance is the supremum of output purified distance over inputs including a reference, using root fidelity $F(\rho,\sigma)=\|\sqrt\rho\sqrt\sigma\|_1$. This is the model of [PC-6847](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6847).

Put $W_+(X)=(\operatorname{Tr}(X)I+X^T)/4$, $W_-(X)=(\operatorname{Tr}(X)I-X^T)/2$, and $\Phi_t=(1-t)W_++tW_-$, $0\le t\le1$. With a *normalized* maximally entangled input their Choi states are $P_+/6,P_-/3$ on the symmetric and antisymmetric subspaces respectively. Thus $t$ is the antisymmetric probability, including at the endpoints.

## Result

Define
$$
 c_0=25/27,\qquad c_1=(3+2\sqrt2)/6,\qquad c_w=1\quad(w\ge2).
$$
For every $t$ the minimum worst-case error over the allowed simulators is attained and equals
$$
 E_w(t)=
 \begin{cases}
 0,&t\le c_w,\\
 \sqrt{t(1-c_w)}-\sqrt{(1-t)c_w},&t>c_w .
 \end{cases} \tag{1}
$$
Consequently the cost at tolerance $\varepsilon\in[0,1]$ is the least of $w=0,1,2$ for which $E_w(t)\le\varepsilon$. Exact simulation uses zero bits through $t=25/27$, one through $t=(3+2\sqrt2)/6$, and two above that value. At $t=99/100$, two bits are necessary at error $0.06$, one suffices and is necessary at $0.07$, and zero suffice at $0.18$.

The two nontrivial endpoint bounds are prior results. Haagerup and Musat proved the zero-bit upper bound on the antisymmetric weight and gave a finite implementation achieving it. Jing-Hong Han proved the sharp one-bit bound, uniform over all finite mixed baths, and exhibited an isometry attaining it. Cope and Pirandola give the binary Werner-state fidelity in Eq. (22) and analyze the maximally entangled probe. We combine these inputs, construct tunable finite dilations and obtain the full cost function. [Haagerup and Musat, Lemma 5.5, Theorem 5.6 and Corollary 5.7](https://arxiv.org/abs/1408.6476) · [Han, issue 408](https://github.com/OpenRSI-Foundation/physics-commons/issues/408) · [Han's pinned proof](https://github.com/youn34756-ship-it/PC-006847/blob/2fd4c252ec183c8aaba46b73944e6ab5ed49c9c2/PROOF.md) · [Cope and Pirandola](https://arxiv.org/abs/1801.05441)

## Proof

**1. Finite twirling.** For any channel $\Psi$ let $s(\Psi)=\operatorname{Tr}(P_-J_\Psi)$. Conjugating its normalized Choi state by $U\otimes U$ is implemented by unitary pre- and post-processing: use $\Psi_U(X)=U\Psi(U^T X\overline U)U^\dagger$. The uniform qutrit projective Clifford group is a finite unitary 2-design. Averaging these conjugations therefore gives exactly the Haar twirl. Its symmetric and antisymmetric irreducible summands have multiplicity one, so the averaged Choi state is $(1-s)P_+/6+sP_-/3$. Implement the average with a maximally mixed label register and controlled unitaries. Twirling preserves $s$, costs no work bits, and produces $\Phi_s$ even when the original simulator is nonunital. [Graydon, Skanes-Norman and Wallman, Clifford designs](https://arxiv.org/abs/2108.04200)

**2. Attained range.** With no pure qubit, Haagerup–Musat's result gives $s\le25/27$, with equality using a maximally mixed qutrit bath. For one pure qubit and bath dimension $b$ the unitary restricted to the input support is an isometry $V:\mathbb C^3\otimes\mathbb C^b\to\mathbb C^3\otimes\mathbb C^{2b}$. Its Kraus blocks are $K_{a b'}/\sqrt b$ for output bath label $a$ and input bath label $b'$. The sector measurement gives
$$
  s(\Psi)=\frac{1}{3b}\sum_{a,b'}\left\|(K_{a b'}-K_{a b'}^T)/2\right\|_{\rm HS}^2 .
$$
Han's uniform isometry inequality bounds this by $c_1$ with equality at bath dimension one. With two pure qubits the three-dimensional environment needed for $W_-$ fits inside four dimensions, attaining $s=1$.

Here are explicit interpolating dilations for every $z\in[0,1]$. Each produces $s=zc_w$ before the same finite twirl.

* With no work bit use Haagerup–Musat's Hermitian unitary $U_*=\mathrm{SWAP}-2|\Omega\rangle\langle\Omega|$ on two qutrits, where $\Omega$ is their normalized maximally entangled vector. Put $U(\theta)=I+(e^{i\theta}-1)(I-U_*)/2$ and $z=\sin^2(\theta/2)$. Because the identity has symmetric Kraus blocks, every skew block is the corresponding one for $U_*$ multiplied by $(1-e^{i\theta})/2$.
* With one work bit write $a=1/\sqrt2$ and $E_{ij}=|i\rangle\langle j|$, using indices $0,1,2$. Han's two Kraus blocks are $L_0=a E_{12}-E_{21},\, L_1=-a E_{02}+E_{20}$. Take the symmetric starting blocks $D_0=\operatorname{diag}(0,1,a)$, $D_1=\operatorname{diag}(1,0,a)$. Each pair separately satisfies the isometry condition. Moreover $\sum_i D_i^\dagger L_i=a(E_{12}-E_{21}-E_{02}+E_{20})$ is skew-Hermitian. Therefore $K_i(z)=\sqrt{1-z}\,D_i+\sqrt z\,L_i$ is an isometry at every setting. Its symmetric starting blocks contribute zero to $s$. This realizes the entire one-bit interval using a single pure qubit before twirling.
* With two work bits place the three Kraus matrices $(E_{ij}-E_{ji})/\sqrt2,\ i<j$, of $W_-$ in three of the four output bath levels. Use the identity as the starting block at the first level and zeros at every other level. The same real square-root interpolation preserves the isometry condition because its cross term is skew-Hermitian, and yields $s=z$.

All of these isometries extend to finite unitaries. Step 1 gives exactly $\Phi_s$ for every intervening real $s$, including irrational weights.

**3. Optimal error including a reference.** For any simulator feed half of a maximally entangled pair into it and measure $\{P_-,P_+\}$ on the joint output. Monotonicity of fidelity gives the lower bound
$$
 P_{\rm worst}(\Phi_t,\Psi)\ \ge\
 \sqrt{1-(\sqrt{ts}+\sqrt{(1-t)(1-s)})^2}
 =|\sqrt{t(1-s)}-\sqrt{(1-t)s}|.
$$
To attain it for a chosen $s$, use $\Psi=\Phi_s$. On every reference input the two competing outputs are mixtures of the *same* two normalized states, with probabilities $t,1-t$ and $s,1-s$. Attaching an orthogonal classical flag gives root fidelity exactly $\sqrt{ts}+\sqrt{(1-t)(1-s)}$. Discarding the flag can only increase fidelity. The maximally entangled input attains equality by its orthogonal Choi sectors. Thus the worst-case distance between the two channels is the binary expression above. It is the sine of the absolute difference of $\arcsin\sqrt{t}$ and $\arcsin\sqrt{s}$. Minimizing over the attained interval gives $s=\min(t,c_w)$ and proves (1).

**Witness for other qutrit targets.** The same maximally entangled probe and sector measurement give $E_w(s(\Lambda))$ as a lower bound on the error of simulating an arbitrary qutrit channel $\Lambda$. The family $\Phi_t$ saturates it at each sector probability. Therefore this is the strongest possible bound as a function solely of that one measured probability and $w$.

In our earlier PC-870 work the same antisymmetric channel and reference-input method yielded a bound for joint simulation of tensor powers in diamond norm. Here the target varies continuously between the two Werner sectors for one copy, and the purified-distance trade-off is attained. Jacob Damböck's separate submission treats Schur channels constructed from graphs. The registered PC-6847 Lean milestone tests Han's endpoint $W_-$ with one bit. Equation (1) across the family, the explicit dilations and the sector witness are submitted for written mathematical review. [Titov, issue 440](https://github.com/OpenRSI-Foundation/physics-commons/issues/440) · [Damböck, issue 442](https://github.com/OpenRSI-Foundation/physics-commons/issues/442)
