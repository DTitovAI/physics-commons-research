# A volume exponent from boundary-weighted creation amplitudes

Denis Titov · Independent researcher

## 1. Statement

Use unit lattice spacing and $\hbar=1$. Consider spins $1/2$ on the cubic $d$-torus $\Lambda$ of side $L$, $d\ge2$. All constants below are independent of $L$ and the perturbation. Use the binary product basis $|S\rangle$, $S\subseteq\Lambda$, with ones on $S$. Write $\Omega=|\varnothing\rangle$, $b(S)$ for the nearest-neighbor edge boundary size, and $\ell(S)$ for the minimum cardinality of a connected lattice set containing $S$. In particular diameter is at most $\ell(S)$.

Let $H_0$ be a Hermitian Hamiltonian of fixed finite range and bounded interaction strength, with both constant strings exact zero eigenvectors. For every nonconstant string suppose
$$
 D(S)=\langle S|H_0|S\rangle\ \ge J b(S),\qquad
 \sum_{T\ne S}|\langle T|H_0|S\rangle|\le\theta D(S),\qquad
 J>0,\quad 0\le\theta<1.                                               \tag{1}
$$
The constants are fixed as $\epsilon\downarrow0$. These are basis-dependent, checkable sufficient hypotheses. The comparison of quadratic forms
$(1-\theta)D\le H_0\le(1+\theta)D$ follows by bounding each off-diagonal pair by its two diagonal weights, with $D$ also denoting the diagonal matrix. This gives exactly the two ground vectors up to span, a uniform gap and an operator surface-cost lower bound. The spin-flip symmetric example in [models.md](models.md) also has the requisite upper interface scale. No assumption of commuting interactions, a conserved excitation number, or an integer spectrum is made.

Perturb by any time-independent Hermitian $V=\sum_X V_X$ of fixed range with $\sup_i\sum_{X\ni i}\|V_X\|\le\epsilon$. Scalars can be subtracted. For the false-vacuum interpretation the bias favors the ones phase. The estimate below does not require its sign. Let $H=H_0+V$ and $\eta=\epsilon/J$.

**Theorem.** For sufficiently small $\eta>0$ and $L^d\ge C \eta^{-d}$ there is a state $\psi=U\Omega$ obtained by a quasi-local unitary dressing of strength $O(\eta)$. For every fixed local probe $O$,
$$
 |\langle\psi,e^{itH}O e^{-itH}\psi\rangle-\langle\psi,O\psi\rangle|
 \le C_O \eta\,\exp[-c \eta^{-d}]\,(1+J|t|)^{d+1}.                        \tag{2}
$$
Initially its expectation differs from that in $\Omega$ by $O_O(\eta)$. Thus the time to any fixed positive local drift satisfies $\log(J t_{\rm life})\ge c' (J/\epsilon)^d$ for small enough $\eta$. One can use the uniform gap scale $\Delta$ instead of $J$ by changing constants for fixed $H_0$. Indeed the one-flip variational energy is at most a fixed multiple of the local interaction norm. The same bounds hold on exchanging the phases.

We prove the cluster construction here and the dressing and real-time estimate in [dynamics.md](dynamics.md). For increasing tori the estimates hold in each thermodynamic limit of the dressed states when the local interactions converge. No limit in which the exchange is sent to zero first is used.

## 2. Creation coordinates

Divide all energies by $J$ for the proof, so $D(S)\ge b(S)$ and the perturbation strength is $\eta$. Let
$$
 c_S=\prod_{i\in S}|1\rangle_i\langle0|,\qquad
 A(a)=\sum_{0<\ell(S)\le K}a_S c_S,\qquad
 \phi=\exp(A(a))\Omega ,
$$
where only nonempty $S$ are included and $K\le|\Lambda|/2$. The products commute and repeated-site products vanish. The vacuum component of $\phi$ is one. These are Kirkwood–Thomas coordinates, compare [Bravyi, DiVincenzo and Loss, §2](https://arxiv.org/abs/0707.1894). We use a surface-weighted norm and a finite volume cutoff in the equations. Given a small fixed $\lambda>0$, put
$$
 |f|_\lambda=\sup_{i\in\Lambda}\sum_{S\ni i}\exp(\lambda\ell(S))|f_S|,
 \qquad \|a\|_\lambda=|Da|_\lambda .
$$
Ignore the scalar coordinate. For the allowed supports,
$$
 b(S)\ge c_d |S|^{(d-1)/d},\qquad |S|/D(S)\le C_d K^{1/d}.           \tag{3}
$$
Indeed, by the discrete Loomis–Whitney inequality some coordinate projection has size at least $|S|^{(d-1)/d}$. At most $|S|/L$ of its fibers are full and each occupied nonfull circle contributes at least two boundary edges. The fraction subtracted is bounded by $2^{-1/d}$. This applies to disconnected and winding sets.

Write $P$ for restriction to the nonempty coordinates of hull size at most $K$. Seek
$$
 P \exp(-A)H\exp(A)\Omega=0 .
$$
The linear term from $H_0$ is $P H_0 P a$ since $H_0\Omega=0$. All other terms form $P F(a)$, with the perturbation included to all orders. Here and below a vector is identified with its computational coefficients.

## 3. The inverse costs a constant even for fixed exchange

Write $H_0=D+W$ in the product basis. In the retained coordinates $P H_0P=(I+B)D$ with $B=P W P D^{-1}$. Its absolute column sums are bounded by $\theta$. A nonzero off-diagonal entry from $S$ to $T$ changes spins in a bounded region meeting $S$. To see the last point, group all local terms flipping the same nonempty set $F$ by expanding them according to the input and output strings on their supports. Their combined flip amplitude depends only on the union $Y_F$ of the supporting sets, within a fixed distance of $F$. On all zeros and on all ones there it vanishes, by the two eigenvector equations. Thus an allowed change attaches at a site of $S$, and every new occupied site is within bounded distance of an old one. Enlarge to bounded connected neighborhoods as needed.

There is a constant $b_0$ such that $\ell(T)\le\ell(S)+b_0$ in one step. After $m$ steps a specified occupied output site $i$ has some occupied input ancestor within distance $b_0m$. Consequently
$$
 |B^m f|_\lambda
 \le C(1+m)^d\big(\theta\exp(\lambda b_0)\big)^m |f|_\lambda.           \tag{4}
$$
For clarity, sum **first** over starting sets containing at least one site of the ball around $i$. For each such set the sum of the absolute path weights over all continuations is at most $\theta^m$. The initial sum is bounded by the number of ball sites times $|f|_\lambda$. The number of possible ancestor paths is not a further multiplicative factor. Truncation only deletes paths. Choose $\lambda>0$ with $\theta\exp(\lambda b_0)<1$. Summation gives
$$
 \|(P H_0P)^{-1} P f\|_\lambda\le C_* |f|_\lambda .                 \tag{5}
$$
The constant can deteriorate as $\theta\uparrow1$ and stays finite at every fixed $\theta<1$. This is where pointwise positivity of the physical gap alone would not justify the argument.

## 4. Only the perturbation pays the volume factor

Decompose $H_0$ into its finite-range diagonal terms and the grouped flip terms of Section 3. Each latter term is Hermitian, kills both constant strings on its support, and has zero rows on those strings. The regrouping increases local norm by only a fixed factor since each original bounded set has a bounded number of possible flips and every new support lies within fixed distance of its flip. For a local term $h_Y$ expand the similarity transform in commuting derivations $h\mapsto [h,c_S]$:
$$
 \exp(-A)h_Y\exp(A)=
 \sum_{j=0}^{2|Y|}\frac1{j!}
 \sum_{S_1,\ldots,S_j} a_{S_1}\cdots a_{S_j}
 [\ldots[h_Y,c_{S_1}],\ldots,c_{S_j}].                              \tag{6}
$$
Every input set must meet $Y$. In a surviving product the creation factors on each side of $h_Y$ have disjoint supports on that side, proving the degree cutoff. Applied to $\Omega$ the output has coefficient sum bounded by $2^{j+|Y|}\|h_Y\|$ per tuple before the factors $a$. Outside $Y$ the output pattern is fixed or the product vanishes. Every output $T$ satisfies $\ell(T)\le b_1+\sum_\nu\ell(S_\nu)$ for a fixed bound $b_1$ on the size of a connected envelope of $Y$.

For an off-diagonal grouped term and $Y\subseteq S_\nu$, the corresponding first commutator is zero by the constant rows and columns. For a diagonal term this first commutator is a scalar times $c_{S_\nu}$ and every further commutator vanishes. Since the derivations commute, **every** input at order $j\ge2$ for $H_0$ must meet $Y$ without containing $Y$. Terms with this property for a specified input $S$ have total norm at most $C b(S)$: each straddles a nearest-neighbor boundary bond within a fixed radius. For $V$ the corresponding sum is at most $\eta |S|$ since only intersection is required.

Set $x=\|a\|_\lambda\le1$. To bound the rooted output sum at $i$, separate two possibilities, overcounting if needed.

* If $i\in Y$, sum the local norms at $i$. Each input touching $Y$ contributes at most $|Y|x$ after including its exponential weight.
* If $i\in S_1$ (or another input), sum first at fixed $S_1$ over the allowed $Y$ meeting it. The other inputs contribute at most $(C x)^{j-1}$. The cost of the $Y$ sum is at most $C D(S_1)$ for the nonlinear $H_0$ terms and $C \eta K^{1/d}D(S_1)$ for the perturbation, by (3). Finally sum the rooted $S_1$ with its own weight.

All constants absorb fixed ranges and $\exp(\lambda b_1)$. The order-zero contribution is bounded by $C\eta$ off the vacuum. Writing $F$ for the terms defined in Section 2, these estimates yield
$$
 |F(a)|_\lambda\le C(\eta+\eta K^{1/d}x+x^2),\quad
 |F(a)-F(a')|_\lambda\le C(\eta K^{1/d}+x+x')\|a-a'\|_\lambda .          \tag{7}
$$
For the second estimate telescope each multilinear term and use the same rooting with the corresponding factor replaced by the difference, whether or not it bears the root. Both estimates hold **before** output truncation. The full linear map $a\mapsto H_0a$ has norm at most a fixed constant from $\|\cdot\|_\lambda$ to $|\cdot|_\lambda$ by the one-step estimate of Section 3, including transitions out of the cutoff. The all-ones coordinate receives no such transition.

## 5. Cutoff and residual

Take $K=\lfloor(\delta/\eta)^d\rfloor$ with a fixed small $\delta>0$. Then $\eta K^{1/d}\le\delta$. By (5) and (7) the map
$$
                   a\longmapsto -(P H_0P)^{-1}P F(a)
$$
is a contraction of a ball of radius $M \eta$ into itself. For example choose $M\ge 4C_* C+1$, then $C_* C\delta\le1/8$, then $\eta$ small enough that $M \eta\le1$ and $2 C_* C M \eta\le 1/4$. This fixes $a$ with constants independent of the torus. All nonempty coefficients of $\exp(-A)H\exp(A)\Omega$ have total rooted norm $O(\eta)$ in $|\cdot|_\lambda$ and vanish for $\ell(T)\le K$. Denote the remaining nonempty coefficients by $r_T$ and the scalar by $E$. As $c_T$ commutes with $\exp(A)$, the normalized state $\psi=\phi/\|\phi\|$ satisfies exactly
$$
 (H-E)\psi=R\psi,\qquad R=\sum_{\ell(T)>K} r_T c_T,\qquad
 \sup_i\sum_{T\ni i}\exp(\lambda\ell(T)/2)|r_T|
 \le C \eta\,\exp(-\lambda K/2).                                      \tag{8}
$$
No bound on the global condition number of $\exp(A)$ is needed. Neither Hermiticity of $R$ nor reality of $E$ is implicit in (8). Replacing $R$ by its Hermitian part would in general be wrong. The [next step](dynamics.md) converts (8) into a local real-time bound.
