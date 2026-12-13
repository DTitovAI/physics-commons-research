# Energy diffusion in probability from a fourth-tensor rotation estimate

Denis Titov · Independent researcher · PC-2944 · Proposed written solution

## Result and hypotheses

Use the two models in [PC-2944](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2944). Springs have strength $K>0$ and pinning frequency $m>0$. Take periodic boundary conditions. For scalar momentum rotations on neighboring pairs use independent Brownian motions and vector fields $\sqrt\gamma\,G_x$, $\gamma>0$ as in [modes.md](modes.md). For the planar model of [Canestrari, Liverani and Olla](https://arxiv.org/abs/2310.13338) (CLO), take $K=1$, the prescribed smooth expanding map and centered smooth force with Birkhoff variance $2\gamma>0$, and $\epsilon_N\le N^{-\alpha}$, $\alpha>6$. Initial phases are independent of each other and of mechanical data with the regularity of CLO Definition 2.2. A uniform bound on the $W^{1,1}$ norms of the densities suffices. See [the scope note](scope.md) for the distinction if smoothness is read without any uniformity.

For fixed $t>0$ and a smooth periodic test $\phi$, write $\pi_N(t)(\phi)=N^{-1}\sum_x\phi(x/N)e_x(N^2t)$. In the order scalar bonds and planar chaotic rotations the respective coefficients are
$$
 D_{\rm bond}=\gamma/2+V/\gamma,\qquad D_{\rm map}=V/\gamma,\qquad
 V=\frac{m^2+2K-\sqrt{(m^2+2K)^2-4K^2}}4.
$$
With $\phi_t=\exp(tD\partial_u^2)\phi$, the following holds conditionally on any mechanical initial state of total energy $E$,
$$
 \mathbb E\big| \pi_N(t)(\phi)-\pi_N(0)(\phi_t)\big|^2
       \le o(1)\,(E/N)^2 .                                         \tag{11}
$$
The error is uniform on the energy sphere. In particular on $E=N$ the variance vanishes for concentrating initial empirical measures. More generally the uniform initial second-moment assumption of the question bounds $\mathbb E(E/N)^2$ by Jensen. Thus (11) and concentration at the initial time give the claimed convergence in probability to the deterministic heat flow. This argument does not require uniform integrability of $(E/N)^2$ to deduce convergence in probability. For unrestricted random total energies such integrability would matter for a claim of variance convergence about the deterministic limit.

Two appendices, [modes.md](modes.md) and [transfer.md](transfer.md), form part of the proof. The first identifies a quadratic observable corrected for the mechanical oscillations. Here we prove that its noise has vanishing accumulated variance. The second transfers the degree-four assertion to the deterministic model over the required time window.

## 1. Fourth-tensor bound for both Brownian models

First use either scalar bond rotations or independent planar Brownian **site** rotations $\sqrt{2\gamma}\,J$ on each momentum. Normalize $z=(r,p)$ to unit energy norm as in the first appendix, retaining two real components in the planar model. Fix microscopic duration $R_0=N^2t$ and write $\overline{\mathbb E}$ for time average of expectation on $[0,R_0]$. Put $M=\overline{\mathbb E}\,z^{\otimes4}$ in the real Hilbert tensor power. For a skew operator $U$ write $\widehat U$ for the sum of its actions in the four slots, a skew operator with $\|\widehat U\|\le4\|U\|$ and $[\widehat U,\widehat W]=\widehat{[U,W]}$.

Let $H_i$ be the unit noise generators ($G_i$ on scalar bonds or $J$ at momentum site $i$). With $c=\gamma/2$ or $\gamma$ respectively, define $S=c\sum_i\widehat H_i^2$. The following estimates have constants independent of the number of sites,
$$
 \sum_i\|\widehat H_i X\|^2\le C\|X\|^2,\qquad
 \|(\widehat B+S)M\|\le 2/R_0,\qquad
 \sum_i\|\widehat H_i M\|^2+\|\widehat B M\|^2\le C/R_0             \tag{12}
$$
for $R_0\ge1$. For the first, sum the squares slot by slot, using $\sum H_i^*H_i\le2 I$. The tensor Itô equation integrated over the interval gives the second as the difference of two expected unit tensors divided by duration. Pair it with $M$ of norm at most one to control the first term of the last estimate. Since $-S$ is positive and bounded, $\|SM\|^2\le\|S\|\langle M,-SM\rangle$. Subtracting the noise gives the remaining term. This is a time-average argument and uses no estimate on the initial Fourier fourth moments.

### Recovering bond rotations from site rotations

For either model let $G_i$ rotate the entire pair $(p_i,p_{i+1})$ by the same real angle on every component. Then
$$
 \sum_i\|\widehat G_i M\|^2\le C/R_0 .                            \tag{13}
$$
This is already (12) for scalar bonds. For the planar case let $P_i$ on the site space project onto site $i$ (both components), and use $B$ from [modes.md](modes.md) tensored with the component identity. Set
$$
 B_i=-[H_i,[H_i,B]]
      =\begin{pmatrix}0&\Omega P_i\\-P_i\Omega&0\end{pmatrix}.
$$
In $[B_i,B_{i+1}]$ only the momentum block survives. It equals
$-P_i\Omega^2P_{i+1}+P_{i+1}\Omega^2P_i=K G_i$ there, up to the orientation of $G_i$. This uses the adjacent entry $-K$ of the spring matrix, not a lower bound on any long-range square-root kernel.

For the quantitative implication, 
$$
 \sum_i\|[\widehat H_i,\widehat B]M\|^2
 \le 2\sum_i\|\widehat H_i\widehat B M\|^2+
      2\|\widehat B\|^2\sum_i\|\widehat H_i M\|^2\le C/R_0 .
$$
Commuting once more with $\widehat H_i$ gives the same bound for the sum of $\|\widehat B_i M\|^2$, using uniform individual operator norms. For the final commutator the bound follows from the two sums for $\widehat B_i M$ and $\widehat B_{i+1} M$. This proves (13) with no factor of $N$ lost in forming the brackets.

### Delocalization on the diffusive window

Let $A_i=|p_i|^2$ (one or two real components) and $P_4=\overline{\mathbb E}\sum_i A_i^2$. For $1\le d<N/2$ rotate momenta $i,i+d$ by any angle. A word of at most $2d-1$ neighboring rotations does this up to an irrelevant choice of sign of the angle. Move the far site next to the first by quarter turns, apply the rotation and undo the moves. A single factor changes $M$ by norm at most $\pi\|\widehat G_j M\|$, by integration of the orthogonal group action. In a telescoping sum the factors on the left are isometries and each difference is applied directly to $M$. Pair with the tensor for $|p_i|^4$, whose norm is bounded independently of $i,N$, then sum over $i$. Each translated step costs at most $C\sum_j\|\widehat G_j M\|\le C\sqrt{N/R_0}$. Thus the total error for this comparison is at most $Cd\sqrt{N/R_0}$.

Averaging the rotated fourth power in the angle yields
$$
 \frac38(A_i^2+A_{i+d}^2)+\frac14 A_i A_{i+d}
     +\frac12(p_i\cdot p_{i+d})^2
 \le \frac38(A_i^2+A_{i+d}^2)+\frac34 A_i A_{i+d}.
$$
After summation and rearrangement,
$$
 P_4\le 3\overline{\mathbb E}\sum_i A_i A_{i+d}
              +C d\sqrt{N/R_0}.
$$
Average over $d=1,\ldots,L<N/2$ and use $(\sum_i A_i)^2\le1$. Taking $L=\lfloor N^{1/4}\rfloor$ for large $N$ gives
$$
 P_4\le 3/L + C L\sqrt{N/R_0}=O_t(N^{-1/4}).                    \tag{14}
$$
Only the averaged local fourth powers of momentum are needed.

## 2. From the test mode to a law of large numbers

Fix $l$ and $k=2\pi l/N$. For the covariance of a single sample $C=zz^*$ let $h$ be the Fourier array from [modes.md](modes.md). In the planar case use complex coordinates again. The function $F=2\ell h$ equals $F_k$. The corrected quadratic observable $Y=2 b(k)h$ with $S=L(k)$ satisfies
$$
 |Y-F|\le C |k|\sqrt N,\qquad dY=a(k) F\,ds+d\mathcal M_s ,
                                                                    \tag{15}
$$
where $s$ is microscopic time and $\mathcal M$ a complex martingale. The drift follows by applying the quadratic generator to the sample and using $bL=a\ell$. The bound follows from the norm estimate in the first appendix. The martingale bracket below denotes the sum of the real and imaginary brackets.

Write the coefficient matrix of $Y$ as the sum of the modulation, $k$ times a uniformly operator-bounded matrix, and a remainder of operator norm $O(k^2\sqrt N)$ by (3) and the final paragraph of [modes.md](modes.md). For the modulation the site derivative is zero and the bond derivatives have absolute value at most $C|k||p_i||p_{i+1}|$. Their squared sum is bounded by $Ck^2\sum_i A_i^2$. For any matrix $U$ of bounded norm, differentiating $z^*Uz$ along $H_i z$ gives the bound
$$
 |X_{H_i}(z^*Uz)|^2\le
 C\|P_{S_i}p\|^2\big(\|P_{S_i}Uz\|^2+\|P_{S_i}U^*z\|^2\big)
$$
where $P_{S_i}$ selects the one or two active momenta. Bounded overlap, Cauchy–Schwarz and $\|z\|=1$ bound the squared sum by $C\|U\|^2(\sum A_i^2)^{1/2}$. This also applies in complex coordinates with $H_i=iP_i$. For the remainder use simply $\sum A_i^2\le1$. Integrating, with (14) and Jensen, gives
$$
 \mathbb E[\mathcal M]_{R_0}
 \le C R_0\{k^2(P_4+\sqrt{P_4})+N k^4\}=O_{l,t}(N^{-1/8}).        \tag{16}
$$
In (15) replace $F$ in the drift by $Y$ with accumulated error $O_{l,t}(N^{-1/2})$, since $R_0|a(k)|=O_{l,t}(1)$. Integrate with the factor $\exp(a(k)(R_0-s))$, bounded uniformly. The Itô isometry and (16) give
$$
 \mathbb E|F(z(R_0))-e^{-4\pi^2 l^2 D t}F(z(0))|^2=o(1)
$$
uniformly in the normalized starting state, by (3)–(4). The zero mode is conserved exactly. Equation (1) and approximation by trigonometric polynomials give (11) for both Brownian models, since energy fractions sum to one and the heat semigroup is a sup-norm contraction.

## 3. Deterministic phases

The site-rotation Brownian case has exactly the variance normalization in [transfer.md](transfer.md). For any fixed smooth real test use the quadratic form on the normalized variables measuring its weighted energy fractions. Its operator norm is at most $\|\phi\|_\infty$ by positivity and conservation, and its Hilbert–Schmidt norm is $O_\phi(\sqrt N)$. Its square has coefficient tensor of norm $O_\phi(N)$. Conditional on the mechanical starting point the initial test in (11) is a bounded constant. Expanding the square, use (10) of the transfer appendix at degrees two and four. At $R_0=N^2t$ the two normalized mean-square errors differ by at most
$$
 C_{\phi,t}N(1+N^2t)\sqrt{\epsilon_N}
       =O_{\phi,t}(N^{3-\alpha/2})=o(1).
$$
For complex tests apply this to both parts. The site-rotation conclusion now proves (11) for the deterministic chain. This use of the fourth tensor requires no spatial stationarity of the initial mechanical law or independence among initial mechanical coordinates. The initial regular product phase law is important.

## 4. What was required

The observable is at a fixed macroscopic time. No uniform-in-time fourth-moment estimate for each site or pathwise heat equation is asserted. [Komorowski, Olla and Simon](https://arxiv.org/abs/2609.11229) study Poisson velocity flips with Fourier fourth-moment control. The averaged tensor comparison (12)–(14) uses continuous rotations, and the second model requires the additional deterministic transfer step. The argument above does not invoke a flip-process conclusion for these different noises.
