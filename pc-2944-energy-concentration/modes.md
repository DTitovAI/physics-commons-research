# Energy coordinates and a quadratic diffusion test

Denis Titov · Independent researcher · Common appendix to PC-2943 and PC-2944

This appendix proves the continuous-time calculation used by both papers. The planar noise is the comparison dynamics for the deterministic system. The scalar bond noise is a separate model in PC-2944.

## 1. Coordinates and the measured energy

Write $x\in\mathbb Z/N$, mass one, spring strength $K>0$ ($K=1$ in the planar question), pinning frequency $m>0$, and
$$
 A=m^2 I+K(2I-\tau-\tau^{-1}),\qquad
 \Omega=A^{1/2},\quad
 \omega(\xi)=\sqrt{m^2+2K-2K\cos\xi},\quad
 B=\begin{pmatrix}0&\Omega\\-\Omega&0\end{pmatrix}.
$$
Here $\tau$ shifts by one site. A planar pair of reals is one complex number with the rotation represented by $i$ (conjugate the identification if necessary). Put $r=\Omega q$ and $z=(r,p)$, so free motion is $\dot z=Bz$. Total energy is $\|z\|^2/2$. After dividing both coordinates by the initial norm we use $\|z\|=1$ throughout. Zero data remain zero. Physical energy fractions are then
$$
 e_x^{\,f}=|p_x|^2+m^2|q_x|^2+K|q_x-q_{x-1}|^2,
 \qquad \sum_x e_x^{\,f}=1.
$$
Put $k=2\pi l/N$ with integer $l$ fixed. The macroscopic Fourier test has the uniform approximation
$$
 \sum_x e^{-ikx}e_x^{\,f}=F_k(z)+O(|k|),
 \qquad F_k(z)=\sum_x e^{-ikx}(|r_x|^2+|p_x|^2).                  \tag{1}
$$
Indeed $\omega$ is analytic in a strip and its Fourier coefficients have a finite exponential moment. The ring kernel is their periodization, by sampling. For $U_{xx}=e^{-ikx}$, both $[\Omega,U]$ and $[\tau,U]$ have operator norm $O(|k|)$ by the absolute row and column sums. In the two position forms commute $U$ past the first factor in $\Omega U\Omega$ and in $(I-\tau)^*U(I-\tau)$. The main terms coincide, and $\|q\|\le m^{-1}$. Either orientation of the bond works.

## 2. Brownian normalizations and the matrix generator

For the planar case use independent site rotations with Stratonovich vector fields $\sqrt{2\gamma}\,iP_x$, $\gamma>0$, where $P_x$ projects onto momentum $x$. For the scalar case use independent bond rotations with fields $\sqrt{\gamma}\,G_x$, where $G_x$ is the skew unit generator on $(p_x,p_{x+1})$. Thus the scalar noise generator is $(\gamma/2)\sum X_{G_x}^2$, with $X_G$ denoting differentiation along $Gz$. This convention covers any fixed positive rate.

On the covariance $C=\mathbb E zz^*$ use the complex Hilbert space of all matrices with Hilbert–Schmidt norm, including for real data. Skew generators $H$ induce $\mathcal H C=[H,C]$. Stratonovich to Itô conversion, or twice differentiating $e^{sH}Ce^{-sH}$, gives
$$
 L C=[B,C]+\mathcal S C,\quad
 \mathcal S=\gamma\sum_x\mathcal H_x^2\quad(H_x=iP_x)
 \quad\text{or}\quad
 \mathcal S=(\gamma/2)\sum_x\mathcal G_x^2 .
$$
For either noise the $rr$ block is untouched, and $rp,pr$ have damping $\gamma$. The planar $pp$ block has damping $2\gamma$ off the diagonal and zero on it. For bonds the diagonal evolves by $\gamma\Delta$, all off-diagonal entries have the term $-2\gamma C_{xy}$, and neighbors also have $-\gamma C_{yx}$, in that block only. This follows from $\sum G_x^2=-2P_p$ and conjugation by a quarter turn in each plane. Take $N\ge5$ without loss in a limit.

## 3. Spatial mode and a uniform inverse

For any matrix $C$ define the block sequence
$$
 h_d=\sum_x e^{-ikx} C_{x,x+d},\qquad
 h(\xi)=\sum_d h_d e^{i\xi d},\qquad \xi\in (2\pi/N)\mathbb Z \pmod{2\pi}.
$$
Use the sum-of-squares norm in $d$ or, equivalently, the normalized Fourier norm in $\xi$ with the Frobenius norm on each block. The map $C\mapsto h$ has norm at most $\sqrt N$. Write $\langle\cdot\rangle$ for the grid average, $I$ for the constant two-by-two identity in frequency, $\ell h=\frac12\langle\operatorname{tr}h\rangle$, $Q=1-I\ell$. In particular $2\ell h$ is the test in (1) on a rank-one matrix.

Translation invariance gives the forward generator on this mode as
$$
 L(k)h(\xi)=\omega(\xi+k)R h(\xi)-\omega(\xi)h(\xi)R+\mathcal S(k)h(\xi),
 \qquad R=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.                 \tag{2}
$$
Indeed the physical matrix has modes $e^{ikx}h_{y-x}$ and acts from frequency $\xi$ to $\xi+k$. The bond diagonal has multiplier $2\gamma(\cos k-1)$, and the neighbor transpose in relative coordinates maps $h_{-d}$ to $e^{ikd}h_{-d}$ for $d=\pm1$. This also defines (2) for small continuous or complex $k$ with uniform bounds on a fixed disk.

At zero $L(0)I=0$ and $\ell L(0)=0$. Its restriction to $Q$ has an inverse bounded independently of $N$. To see this, let $\|h\|=1$, $\ell h=0$, $\eta=\|L(0)h\|$. Taking the negative real part of the inner product with $h$ controls
$$
 \gamma\left(\|h_{rp}\|^2+\|h_{pr}\|^2+
                 \|h_{pp}-\langle h_{pp}\rangle\|^2\right)\le\eta .
$$
On neighbor pairs the two dampings are $\gamma,3\gamma$. The Hamiltonian is skew-adjoint. The $rp$ equation controls $\|\omega(h_{pp}-h_{rr})\|\le\eta+\gamma\|h_{rp}\|$. Pinning and zero mean trace now give $1\le C(\sqrt\eta+\eta)$. This proves the inverse bound in finite dimension. The proof works on the continuous frequency circle as well, replacing the average by normalized integration. There it also applies to the adjoint, whose Hamiltonian has opposite sign. Closed range and trivial adjoint kernel on $Q$ give surjectivity.

## 4. Elimination and diffusivity

For later use take $S(k)=L(k)$ or a uniformly small analytic perturbation with $S(0)I=0$, $\ell S(0)=0$. On a uniform disk the operator $Q S(k)Q$ is invertible on $Q$ by a Neumann series. Put
$$
 b(k)=\ell-\ell S(k)Q\,(QS(k)Q|_Q)^{-1}Q,\qquad
 a(k)=b(k) S(k) I.
$$
Then $b I=1$, $b S=a\ell$ and $\|b-\ell\|\le C|k|$. These are elimination identities, requiring no claim about the long-time spectrum of $S(k)$. If reflection of the lattice intertwines $k$ and $-k$, $a$ is even. At $S=L$, $L'(0)I=\omega'R$ and $L(0)(\omega' R)=-\gamma\omega'R$. Also $\ell L'(0)h=\tfrac12\langle\operatorname{tr}(\omega' R h)\rangle$, and this row is a left eigenvector of $L(0)$ with eigenvalue $-\gamma$ (the trace with $R$ annihilates the commutator with $R$). Consequently
$$
 b'(0)=\ell L'(0)/\gamma,\qquad
 a(k)=-D_N k^2+O(|k|^3),\qquad
 D_N=\langle(\omega')^2\rangle/\gamma+
       \begin{cases}0&\text{sites},\\ \gamma/2&\text{bonds}.\end{cases}       \tag{3}
$$
In the quadratic coefficient the cross term is $-\langle(\omega')^2\rangle/\gamma$. The direct second derivative comes only from the bond diagonal. Remainders are uniform by the disk bound. As $N\to\infty$ the first numerator tends to
$$
 V=\int_{-\pi}^{\pi}\frac{K^2\sin^2\xi}{m^2+2K-2K\cos\xi}\,\frac{d\xi}{2\pi}
   =\frac{m^2+2K-\sqrt{(m^2+2K)^2-4K^2}}4>0.                   \tag{4}
$$
Divide the numerator by the denominator as polynomials in $\cos\xi$, then use the tangent-half-angle substitution for the reciprocal integral. For $K=1$ this gives $1/(m^2+2+m\sqrt{m^2+4})$, agreeing with the planar coefficient in equation (2.14) of [Canestrari, Liverani and Olla](https://arxiv.org/abs/2310.13338) after division by $\gamma$.

The first-order corrected test $2(\ell+k b'(0))h$ is a quadratic form of operator norm at most $1+C|k|$. Indeed its extra row is a trace pairing with the Fourier multiplier $\omega' R/\gamma$ and the unitary modulation, up to reordering. Equivalently insert $C=zz^*$ in (2), pair the Fourier vectors at $\xi$ and $\xi+k$ and apply Parseval. The same bound on the coefficient matrix follows for two distinct vectors by Cauchy–Schwarz. A remainder row of norm $Ck^2$ has associated matrix of Hilbert–Schmidt norm at most $Ck^2\sqrt N$. These two bounds will be used separately.
