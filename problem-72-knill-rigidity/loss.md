# A sharp local loss law with arbitrary vacuum extensions

Denis Titov · Independent researcher · [Problem 72](https://openrsi.foundation/openrsi-physics/#task-frontier-knill-two-ancilla-cz)

Use [the classification and notation](proof.md). Put $p=|g|^2$, $p_*=2/27$ and
$$
 \ell=6-\|M\|_F^2=\operatorname{tr}(I-M^\dagger M).
$$
Physically $\ell$ sums the probabilities of going to unretained outputs in six single-photon experiments, one per retained input. It is six times their mean. It differs from both failure of the herald and loss in the actual four-photon experiment.

**Theorem.** With no bound on the number of vacuum modes,
$$
 \liminf_{\ell\downarrow0,\ \text{exact gates}}\frac{1-p/p_*}{\ell}=\frac1{12}. \tag{9}
$$
In fact there exist finite $C$ and $\ell_0>0$ such that every exact gate with $0<\ell<\ell_0$ satisfies $1-p/p_*\ge\ell/12-C\ell^2$. The coefficient is attained in the limit by exact contractions. This gives no numerical radius and does not exclude disconnected optimizers at appreciable loss.

## 1. Linear control of the distance to the six-mode family

For the lower estimate it suffices to consider gates with $p\ge p_*/2$. The others have $1-p/p_*>1/2$. Any sequence in this range with $\ell\to0$ has, after subselection, a unitary limit solving the same equations. This follows by compactness of the retained contractions and continuity of the forty coefficient constraints. By (5) and the classification we can pass to fixed bypass positions and a fixed choice of discrete relabelings along a subsequence. In this gauge the limit has the form (6). The bypass rows have the exact zeros of §1.1 and length tending to one. Any phase choices at the limit may first be applied to the whole subsequence. The estimates below hold on a neighborhood of each such limit and the constants can be made uniform by compactness.

Rephase the bypass entries to be positive. Then $U=I+O(\ell)$ by the diagonal entries of $I-MM^\dagger$. Since the off-diagonal entries of this positive matrix are also $O(\ell)$, every coupling from a bypass column into the active block is $O(\ell)$, by testing against its bypass row. Hence
$$
 G^\dagger G=I+O(\ell),\qquad
 \ell=\operatorname{tr}(I-G^\dagger G)+\operatorname{tr}(I-U^\dagger U)+O(\ell^2). \tag{10}
$$
All inverses used in §2 stay bounded here. The Gram calculations of §2 give (7) up to a Gram error $O(\ell)$, $P=WN+O(\ell)$ and $\mathcal L(E)=O(\ell)$. Indeed $[I,BK]G=[U,B(I+KD)]$ exactly. Compare row Grams and multiply by the bounded inverses of $B,K$. Also $AN^\dagger=-BD^\dagger+O(\ell)$ and $NN^\dagger=I-DD^\dagger+O(\ell)$.

These approximate equations give linear control as follows.

1. A square matrix with Gram $I+O(\ell)$ lies within $O(\ell)$ of a unitary by polar decomposition. Apply this to (7). Its four entries stay bounded away from zero. Paired moduli in $D$ differ by $O(\ell)$ using the formula in §2.1. The phase of $(m/n)^3$ is within $O(\ell)$ of $\pi$ modulo $2\pi$. Since the limiting ratio $m/n$ is negative, its own phase is within $O(\ell)$ of $\pi$ on this branch. After row and column phases, $D$ thus differs by $O(\ell)$ from a real rotation block with $a>b>0$. Its approximate norm equation gives $3(a^2-b^2)^2=x(1-x)+O(\ell)$ at $x=a^2+b^2$. Replace $a^2-b^2$ by the positive square root of $x(1-x)/3$ at a further cost $O(\ell)$, keeping $x$ fixed.
2. For this corrected block we still have $\mathcal L(E)=O(\ell)$. By §2.3 the scalar multiplier has a simple zero at $1/3$. The plane determinant has a simple zero there as well, and the plane matrix is bounded. Its least singular value is at least a positive constant times $|x-1/3|$, by the product of the two singular values. Since $\|E\|_F$ stays bounded below, $|x-1/3|=O(\ell)$. Thus $D$ lies within $O(\ell)$ of the canonical block and $E$ lies within $O(\ell)$ of the kernel $\operatorname{span}\{I,F\}$ of the fixed linear operator.
3. Now $E/(2/3)=m'I+n'F+O(\ell)$ is unitary up to $O(\ell)$. The two numbers $m'\pm n'$ have moduli $1+O(\ell)$. Normalize them independently to phases. This changes the matrix by $O(\ell)$ and gives the family in §2.4 up to common phase, without dividing by $m'$ or $n'$. If $N_0$ is an exact factor after this phase choice, $Y=N_0^{-1}N$ is unitary up to $O(\ell)$ and $YJY^t=J+O(\ell)$. In each row at least one entry has modulus bounded below and the product of the entries is $O(\ell)$. Thus $Y$ is within $O(\ell)$ of a diagonal or anti-diagonal phase matrix, with the two nonzero phases multiplying to one up to $O(\ell)$. The equivalences of §2.4 absorb these phases and permutations. Recover $B=UP^{-1}$ and $A=U-BKN$ with the same accuracy. This proves the distance estimate.


## 2. A first-order identity uniform over the family

Choose a nearby representative $G_0=G_\theta$ as just proved, in the gauge $U_0=I$. Put $G=G_0(I+r)$ and $U=I+h$ with $h$ diagonal. Both perturbations are $O(\ell)$. All differentials below are at $(G_0,I)$ in the direction $(G_0 r,h)$. Define $L=BKN$ and
$$
 f=\delta(A+L-U),\quad
 z=\delta\left(LJL^t-\frac{\operatorname{per}N}{d}BJB^t-2UJU^t\right),\quad
 e=\delta d/d+\operatorname{tr}h .
$$
For an exact nearby gate $f,z=O(\ell^2)$ by (4) and Taylor expansion. Also $p/p_*=1+2\operatorname{Re}e+O(\ell^2)$. The second derivatives used here are uniformly bounded near the compact family since $d$ stays away from zero.

Put $y=\cos^2\theta$, $\alpha=y/6$, $\beta=\cos\theta/(6\sqrt2)$ and $\gamma=i\cos\theta\sin\theta/3$. The following complex linear functional is a matrix trace:
$$
\begin{aligned}
 e &+\alpha\operatorname{tr} f+\beta(f_{21}-f_{12})+\gamma(f_{12}+f_{21})\\
 &+\tfrac{\beta}{4}(z_{11}-z_{22})+(\tfrac14-\alpha)z_{12}
           -\tfrac{\gamma}{4}\operatorname{tr} z
 =\operatorname{tr}(H_\theta r)+\frac{3+y}{6}\operatorname{tr} h ,\\
 H_\theta&=\begin{pmatrix}(3-y)I/6&V\\V^\dagger&I\end{pmatrix},\qquad
 VV^\dagger=\frac{6+13y-8y^2}{48}I . \tag{11}
\end{aligned}
$$
Here (11) defines $H_\theta$ by the 16 matrix units of $r$. The following details and [gate.py](gate.py) give an exact check of the blocks and of the two coefficients of $h$.

Write $S=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$ in this calculation only and $Y=\cos(\theta/2)I+i\sin(\theta/2)J$. Factor $\operatorname{diag}(I,D_0)$ from the left of $G_0$, where $D_0$ is the fixed rotation block of (6). The resulting matrix is
$$
 \widehat G=\begin{pmatrix}Y^\dagger(-I+\sqrt2 S)Y/3&Y^\dagger(\sqrt2 I-2S)/3\\
 \sqrt2 Y&I\end{pmatrix}.
$$
Indeed $D_0^t J D_0/d_0=M_0=J-Z/\sqrt2$. Write the four blocks of $\widehat G r$ as $a,b,n,k$ and put $n_0=\sqrt2Y$. Then
$$
\begin{aligned}
 \rho&=\delta d/d=\operatorname{tr}(Jk^t M_0),\quad
 p_0=(n_0^t M_0 n_0)_{12},\\
 p_1&=(n^t M_0 n_0+n_0^t M_0 n)_{12}-p_0\rho,\\
 L_1&=bJM_0 n_0+BJ k^t M_0 n_0+BJM_0 n-\rho L ,\\
 f&=a+L_1-h,\quad
 z=T_1+T_1^t,\qquad
 T_1=L_1JL^t-(p_1/2)BJB^t-p_0 bJB^t-2hJ .
\end{aligned}
$$
Inserting each matrix unit into the left of (11) gives entry $ji$ from $r_{ij}=1$. Expanding as Laurent polynomials in $u=\exp(i\theta/2)$ and conjugating by $u\mapsto u^{-1}$ gives the stated blocks and product $VV^\dagger$. There is no finite-angle interpolation.

The lower right block of $H_\theta-I/12$ is $(11/12)I$. Its Schur complement is positive semidefinite since
$$
 \left(\frac{3-y}{6}-\frac1{12}\right)\frac{11}{12}
   -\frac{6+13y-8y^2}{48}=\frac{(1-y)(37-24y)}{144}\ge0 .
$$
Hence $H_\theta\succeq I/12$. Taking real parts of (11) and using (10),
$$
\begin{aligned}
 1-p/p_* &=\operatorname{tr}\big(H_\theta(I-G^\dagger G)\big)
  +\frac{3+y}{6}\operatorname{tr}(I-U^\dagger U)+O(\ell^2)\\
 &\ge \ell/12-O(\ell^2).
\end{aligned}
$$
The two defect matrices are positive semidefinite individually. The inequality holds also when the physical extension uses arbitrarily many vacuum modes because only the six retained rows and columns enter.

## 3. Sharpness by actual exact contractions

At $\theta=0$ put
$$
 \Pi=\frac67(5I_4/4-H_0),\qquad
 X=\begin{pmatrix}
 (89\sqrt2/126)S & -(23\sqrt2/84)I+(10/63)S\\
 (23\sqrt2/84)I+(10/63)S & -(7\sqrt2/36)S
 \end{pmatrix}.
$$
Here $\Pi$ is a rank-two orthogonal projection, $X$ is real skew, and the preceding substitutions at $r=X-\Pi$, $h=0$ give $f=z=0$ and $e=-1/6$. The projection and these linearized equalities are checked exactly in [gate.py](gate.py).

To integrate this direction, keep $U=I$ and work over the reals with variables $(A,B,N,D)$ near $G_0$. As $B$ is invertible we may use $P=B^{-1}$ instead of $B$. In (4) the first matrix equation determines $A$. The derivative of $P\mapsto PJP^t$ onto symmetric matrices is surjective. A preimage of a symmetric $Z'$ is $\delta P=\tfrac12 Z' P^{-t} J$. Thus the seven real constraints have full row rank. The residual used for $z$ is the second equation of (4) multiplied by $B$ and $B^t$, so the kernels of their derivatives coincide on the zero set. By the implicit function theorem a real analytic curve of exact solutions with this tangent exists:
$$
 G(s)=G_0(I+s(X-\Pi))+O(s^2),\quad U(s)=I,\quad s\downarrow0.
$$
An explicit version of this curve gives a separate check. Use the linear perturbations $N(s),D(s)$ from the tangent above, and $P_l(s)=P(0)-sP(0)\delta B P(0)$. Form
$$
 R_s=(Q(s)JQ(s)^t-\operatorname{per}(N(s))J/d(s))/2,\qquad
 S_s=P_l(s)JP_l(s)^t.
$$
Both are symmetric, invertible near zero, and $R_s-S_s=O(s^2)$ by the tangent equations. Take the near-identity square root $C_s=(R_s S_s^{-1})^{1/2}$ by the convergent binomial series. Since $(R_s S_s^{-1})S_s=S_s(R_s S_s^{-1})^t$, one has $C_s S_s=S_s C_s^t$. Then $P(s)=C_s P_l(s)$ has $P(s)JP(s)^t=R_s$ and the prescribed tangent. Recover $B(s)=P(s)^{-1}$ and $A(s)=I-B(s)Q(s)$.

Add identity bypasses and zeros in the coupling positions. Now $G(s)^\dagger G(s)=I-2s\Pi+O(s^2)$. The unscaled curve need not be contractive. Multiplying the **entire** six-mode matrix by $1-K s^2$ for a sufficiently large fixed positive scalar $K$ makes it contractive for small $s>0$, since the possible excess of the squared norm is at most a constant times $s^2$. Each original amplitude is homogeneous of degree four, preserving exactness and all first derivatives. Every contraction admits a passive unitary extension, for example by dilating its singular values independently with extra vacuum modes. We obtain
$$
 \ell=4s+O(s^2),\qquad 1-p/p_*=s/3+O(s^2).
$$
This proves attainability of the limiting ratio in (9). Alternatively, normalize the entire circuit by $\max(1,\|G(s)\|_{\rm op})=1+O(s^2)$. The diagnostic [curve.py](curve.py) does this and evaluates every original detector amplitude by a separate permutation sum. Its numerical output illustrates the limit. The proof uses the exact tangent and the curve above.

