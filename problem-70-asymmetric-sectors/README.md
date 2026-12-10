# Asymmetric exclusions on the two-qutrit absolute-PPT boundary

Denis Titov, independent researcher. Partial result for OpenPhysics Problem 70.

For a rank-four orthogonal projector $P$ on $\mathbb C^3\otimes\mathbb C^3$, set $R_t(P)=I+tP$ and $\rho_t(P)=R_t(P)/(9+4t)$. The endpoint at which all global orientations are PPT is $t_*=(1+\sqrt{17})/4$. It corresponds to white-noise fraction $p_*=9(10-\sqrt{17})/83$ in $pI/9+(1-p)P/4$. Arunachalam, Johnston and Russo determined this threshold and reported that entanglement tests on $10^5$ random orientations found no counterexample. Our results give sufficient conditions for separability of the given orientation, including orientations outside every local sign basis. [Theorem 7 and the ensuing numerical study](https://arxiv.org/abs/1405.5853) · [Problem 70](https://openrsi.foundation/openrsi-physics/#task-frontier-appt-separability)

**Main theorem.** Choose any local two-level spaces $A,B$. Suppose $P$ splits into a rank-one projector on $A\otimes B$ and an arbitrary rank-three projector on its five-dimensional orthogonal complement. The sharp uniform separability threshold in this class is $p_*$. The split permits unrestricted complex mixing within each sector. It includes every rank-four core attaining maximal Schmidt-rank-two negativity. Our direct construction uses two qubit–qutrit blocks and one two-qubit block. A polynomial certificate verifies the remaining scalar inequality over the entire four-parameter domain. [Full proof and certificate construction](mixed.md) · [Sharpness and explicit asymmetric examples](sharp.md)

For a counterexample with this rank-four spectrum the raw negativity would therefore have to lie **strictly between** $(5\sqrt{17}-15)/32$ and $1/2$. The lower exclusion is proved below. For the upper exclusion, equality forces the sector split in the main theorem.

## 1. A necessary condition on the undiluted projector

Use $\Gamma$ for partial transpose on Bob, $\mathrm{SR}$ for Schmidt rank and $\|\cdot\|_\infty$ for operator norm. Define
$$
\eta_2(P)=\max\left(0,-\min_{\|z\|=1,\,\mathrm{SR}(z)\le2}
                 \langle z|P^\Gamma|z\rangle\right),\qquad
m(P)=\min\{\|\operatorname{Tr}_A P\|_\infty,\|\operatorname{Tr}_B P\|_\infty\}.
$$
Then $R_t(P)$ is separable whenever $t(m(P)+8\eta_2(P))\le5$, for $t\ge0$. In particular, entanglement at $t_*$ requires
$$
\eta_2(P)>\frac{5/t_*-m(P)}8\ \ge\
\frac{5\sqrt{17}-15}{32}=0.1754852540\ldots .
$$
Thus the raw state $P/4$ would have to be one-copy distillable, with a Schmidt-rank-two test giving expectation strictly below $-(5\sqrt{17}-15)/128$ on $(P/4)^\Gamma$. This constraint is on the state before white noise is added. [Distillability criterion](https://arxiv.org/abs/quant-ph/9910022)

**Proof.** Put $X=P+\eta_2(P)I$. On Bob take the twelve rank-two projections $Q=I-uu^\dagger$, with $u=(e_i+\zeta e_j)/\sqrt2$, $i<j$ and $\zeta\in\{1,-1,i,-i\}$. For every three-by-three matrix $Y$,
$$
\sum_Q QYQ=5Y+\operatorname{Tr}(Y)I,\qquad \sum_Q Q=8I.
$$
Expansion on the matrix units proves both identities. Each compression $(I\otimes Q)X(I\otimes Q)$ is positive and supported on a $3\otimes2$ space. After partial transpose, its expectation is that of $X^\Gamma$ on the projection of the test vector to $\mathbb C^3\otimes\operatorname{ran}\overline Q$. Every such vector has Schmidt rank at most two. Each compressed operator is therefore PPT and separable. Summing gives the separable operator $5P+P_A\otimes I+8\eta_2(P)I$, with $P_A=\operatorname{Tr}_B P$. Multiply by $t/5$ and complete to $R_t(P)$ using a positive operator on Alice times the identity on Bob. The same argument on the other party gives the stated minimum, since partial transpose on Alice is the full transpose of partial transpose on Bob. This proof uses the low-dimensional PPT theorem and a finite local compression average. [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038)

Take unit top eigenvectors $a,b$ of the two marginals. The operator $|a\rangle\langle a|\otimes I+I\otimes |b\rangle\langle b|$ has eigenvalues $2,1,1,1,1,0,0,0,0$. Its trace against a rank-four projector is at most five, giving $m(P)\le5/2$. In particular $I+2P$ is separable whenever $\eta_2(P)=0$, including every PPT projector.

## 2. Explicit distances

Write $\|\cdot\|_2$ for the Hilbert–Schmidt norm. Suppose $P_0$ is rank four and $S=I+vP_0$ is separable for some $v>t_*$. Put $\phi(v)=16v^2-8v-9$. For $v\ge4/3$ set
$$
r(v)^2=\frac{16t_*v-4(t_*+v)-9-\sqrt{7\phi(v)}}{4t_*v}.
$$
Every rank-four $P$ with $\|P-P_0\|_2\le r(v)$ gives a separable $\rho_{t_*}(P)$. For an arbitrary trace-one state, including changes of spectrum, the entire Hilbert–Schmidt ball of radius $9(1-t_*/v)/((9+4t_*)\sqrt{72})$ about $\rho_{t_*}(P_0)$ is separable.

**Proof.** Use $\Phi(A,B)=8\operatorname{Tr}(AB)-\operatorname{Tr}(A)\operatorname{Tr}(B)$ and $\Phi(A)=\Phi(A,A)$. The separable-ball theorem applies when a Hermitian operator has positive trace and $\Phi(A)\le0$. Such an operator is positive, since a negative eigenvalue would force the other eight squared eigenvalues to sum to more than $(\operatorname{Tr}A)^2/8$. [Gurvits and Barnum](https://arxiv.org/abs/quant-ph/0204159)

With $R=R_{t_*}(P)$ and $d=\|P-P_0\|_2$, the identity $\operatorname{Tr}(PP_0)=4-d^2/2$ gives
$$
\Phi(R)=7,\quad \Phi(S)=\phi(v),\quad
D=\Phi(R,S)=16t_*v-4(t_*+v)-9-4t_*v d^2 .
$$
For $d\le r(v)$ one has $D\ge\sqrt{7\phi(v)}$. Subtract the separable multiple $D S/\phi(v)$. The residual $B$ satisfies $\Phi(B)=7-D^2/\phi(v)\le0$. Its trace is positive, since $\phi(v)\operatorname{Tr}B\ge160v(v-t_*)>0$. Restoring the subtracted term proves the first assertion. For the second, decompose $\rho_{t_*}(P_0)$ into $\rho_v(P_0)$ and $I/9$, with coefficient of the latter equal to $9(1-t_*/v)/(9+4t_*)$. Use the trace-one separable ball of radius $1/\sqrt{72}$ around $I/9$.

Two applications give explicit regions.

* **One-copy-undistillable cores.** Section 1 gives $v=2$, hence $r(2)=0.4777888748\ldots$ in projector distance for every such core.
* **Five orthogonal product vectors in the kernel.** If these five projectors are $q_i$, then $P_0+q_i$ is separable for every $i$. Its complement is the span of the other four, and any four orthogonal bipartite product vectors can be completed to a product basis. Summing gives the known separable seed $I+4P_0$. Thus $r(4)=0.7980794398\ldots$. Allowing arbitrary spectra gives radius $0.0510541420\ldots$ in Hilbert–Schmidt distance between trace-one states, or at least $0.0361007300\ldots$ in trace distance. For traceless Hermitian perturbations $\Delta$, $\|\Delta\|_2\le\|\Delta\|_1/\sqrt2$. The completion argument and the separability of the seed follow from DiVincenzo et al. We use that seed to bound nearby orientations at the APPT endpoint. [DiVincenzo, Mor, Shor, Smolin and Terhal, Theorem 3 and Eq. (3.4)](https://arxiv.org/abs/quant-ph/9908070)

Four orthogonal product vectors $q_1,\ldots,q_4$ already give a separate region. Put $S=I-\sum q_i$ and $a=\sum\operatorname{Tr}(Pq_i)$. The same completion theorem makes this rank-five $S$ separable. Now $\Phi(S)=15$ and $\Phi(R_t(P),S)=-5+t(12-8a)$. At $t_*$ a sufficient condition is
$$
a\le\frac{12t_*-5-\sqrt{105}}{8t_*}=0.0119425715\ldots .
$$
Indeed the same subtraction yields $\Phi(B)\le0$ and $\operatorname{Tr} B\ge32/3$. When the four vectors are in the kernel, take $a=0$ and $t=\sqrt{5/3}$. The discriminant condition is now $160-96t^2=0$ and $12t-5>0$. Mixing with the identity gives separability for all $0\le t\le\sqrt{5/3}$.

## 3. Asymmetry and exact certificates

The five real Tiles product vectors are proportional to $e_0\otimes(e_0-e_1)$, $(e_0-e_1)\otimes e_2$, $e_2\otimes(e_1-e_2)$, $(e_1-e_2)\otimes e_0$, and $\mathbf1\otimes\mathbf1$. Their complementary projector is a genuinely asymmetric centre relative to the earlier simultaneous-sign criterion, even after arbitrary local unitary basis changes. To see this, put $A=\operatorname{Tr}_B P$, $B=\operatorname{Tr}_A P$ and $C=\operatorname{Tr}_B[(I\otimes B)P]$. Simultaneous diagonal sign invariance forces $A,B$ to be diagonal in their respective sign bases and forces $C$ to be diagonal on Alice. The norm of $[A,C]$ is unchanged by local basis changes. For Tiles it is exactly $5/36$ in Hilbert–Schmidt norm. [Previous sign result](https://github.com/OpenRSI-Foundation/physics-commons/issues/430) · [Original Tiles construction](https://arxiv.org/abs/quant-ph/9808030)

For a strongly distillable example covered by the four-vector result, take $S$ spanned by $00,01,11,20,22$ in the product basis. In that ordering let $v=(1,1,3,3i,1)/\sqrt{21}$ and put $P=S-vv^\dagger$. For $z=(|10\rangle+i|21\rangle)/\sqrt2$ one has $\langle z|P^\Gamma|z\rangle=-3/7$. The same commutator is nonzero. Thus the four-vector criterion also reaches points past the distillability screen.

Separately, we give 248 explicit Gaussian-rational four-planes. For each, the certificate provides columns $V$ and local diagonal allocations. Compute $P=V(V^\dagger V)^{-1}V^\dagger$. Write $I+tP$ in Bob's three-by-three block form with Alice matrices $A_j$ on the diagonal and $B_{jk}$ off the diagonal. For each $j<k$ take the two-column operator with diagonals $c_{jk}A_j,c_{kj}A_k$ and off-diagonal $B_{jk}$. The allocations are nonnegative with $\sum_{k\ne j}c_{jk}=1$, so the three operators sum to the input. The exact verifier checks all three operators and their partial transposes by positive leading determinants. Each is separable on $3\otimes2$. In 235 certificates $t=2$, in eight $t=3/2$, and in five $t=4/3$. Each value exceeds $t_*$, so the same orientation is separable at the endpoint. All 248 commutators are nonzero. The count includes 240 integer-generated examples and eight rationalized adversarial search endpoints.

The exact pairs of local marginal purities also distinguish all 248 examples up to local basis changes and interchange of the parties. The general interval between the absolute-PPT endpoint and the unrestricted sufficient noise level from the previous submission remains open in this work. The radii in Section 2 pertain to their specified centres. A uniform numerical radius for the entire previous sign family remains a separate question. The mathematical statements are submitted for written review. The arithmetic and finite examples can be replayed with Python 3 and SymPy by running **python3 verify.py** from this directory. [Certificates](certificates.json) · [Verifier](verify.py) · [Work log](log.md)
