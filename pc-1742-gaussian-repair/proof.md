# A common measurement up to a vanishing relative gap

Denis Titov · Independent researcher · [PC-1742](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1742)

## Theorem

Let $v_d$ be the critical visibility for joint measurability of all depolarized POVMs in dimension $d$. Write $b_d=(H_d-1)/(d-1)$ for the projective value. All logarithms are natural. For every real $L\ge32$,
$$
 d\ge256 e^L L^2\log L\quad\Longrightarrow\quad
 (L-2)/d\le v_d\le b_d.                                           \tag{1}
$$
In particular
$$
 d v_d\ge \log d-2\log\log d-\log\log\log d-O(1),
 \qquad \lim_{d\to\infty}v_d/b_d=1 .
$$
Indeed choose equality in the dimension condition for large $d$, then use $L\le\log d$. The upper bound is the projective result in the question. The parent below is independent of the POVM. Simulation at the asserted visibility is exact. Finite-dimensional equality at $b_d$ is left open in general.

A separate, often more useful finite estimate holds for any $L,u>0$. Put $\mu=d e^{-L}$, $J(u)=(1+u)\log(1+u)-u$. Then
$$
 d v_d\ \ge\ \frac{L}{1+u+8(L+2)\sqrt{\min(1,\exp(L-\mu J(u)))}}.   \tag{2}
$$
Use either estimate or any stronger available bound. The proof has three components.

## 1. Moment correction with dimension-free cost

Take $Z$ a standard circular complex Gaussian with independent coordinates of mean square one, and put $W=ZZ^*$. For Hermitian $Y$ use the real pairing $\operatorname{tr}(YB)$ and the norm
$$
 D(Y)^2=\mathbb E(\operatorname{tr}(YW))^2=(\operatorname{tr}Y)^2+\operatorname{tr}(Y^2).
$$
Denote its dual norm by $D^*$. If $D^*(B)\le a$, there is a real measurable $g$ with
$$
 \mathbb E[g W]=B,\qquad |g|\le4a\quad\text{almost surely}.          \tag{3}
$$
Indeed after diagonalization the centered part of $Q=Z^*YZ$ is $\sum\lambda_j(E_j-1)$ with independent unit exponentials. Its fourth moment is $3(\sum\lambda_j^2)^2+6\sum\lambda_j^4$. Consequently
$\|Q\|_4\le |\operatorname{tr}Y|+\sqrt3\|Y\|_F\le 2D(Y)$.
Interpolation $\|Q\|_2^3\le\|Q\|_1\|Q\|_4^2$ gives $\mathbb E|Q|\ge D(Y)/4$.
The image of the real $L^\infty$ unit ball under $g\mapsto\mathbb E[gW]$ is compact by weak-star compactness and integrability of the entries, and convex. Its support function is $\mathbb E|Q|$. Separation proves (3). The trace in this norm matters for the uncentered second moment.

## 2. Rare events and conservative repair

Refine a finite POVM into effects $d p_i P_i$, $P_i=e_i e_i^*$ with $\|e_i\|=1$, $p_i>0$, $\sum p_i P_i=I/d$. Thus $\sum p_i=1$. Write $w_i=d p_i$, $X_i=|e_i^*Z|^2$ and set
$$
 q_i=e^L{\bf1}_{X_i>L},\qquad S=\sum p_iq_i,\qquad
 A=\{S>1+u\},\qquad r_i=q_i{\bf1}_{A^c}.
$$
Because $X_i$ is exponential, conditioning on $X_i>L$ replaces $X_i$ by $L+E$ and preserves a uniform phase and the independent Gaussian complement. Thus
$\mathbb E[q_i W]=I+L P_i$.
Let $\eta$ dominate every $\Pr(A\mid X_i>L)$, and $\epsilon=(L+2)\sqrt\eta$. The discarded matrix $B_i=\mathbb E[(q_i-r_i)W]$ satisfies $D^*(B_i)\le\epsilon$.
To check this, write $Y$ in blocks $(y,b^*;b,C)$ along $e_i$. Conditional Cauchy-Schwarz applies since
$$
 \mathbb E[Q^2\mid X_i>L]
 =(\operatorname{tr}Y+Ly)^2+y^2+\operatorname{tr}(C^2)+2(1+L)\|b\|^2
 \le (L+2)^2 D(Y)^2 .
$$
The phase removes the mixed terms. The squared mean is bounded using $1+L^2$ and the remaining terms using $1+L$.

For each pair choose $g_{ij}=-g_{ji}$ by (3) with moment $B_i-B_j$, and take $g_{ii}=0$. We have $|g_{ij}|\le8\epsilon$. Define
$$
 \alpha=(1+u+8\epsilon)^{-1},\qquad
 f_i=p_i\left[1+\alpha\left(r_i-\sum_j p_jr_j+\sum_j p_jg_{ij}\right)\right]. \tag{4}
$$
Antisymmetry gives $\sum f_i=1$ pointwise and $\sum p_jr_j\le1+u$ gives $f_i\ge0$, up to a common null set which can be set to the prior. There is no division by an empirical sum that might be zero. The pair correction cancels $-B_i+\sum p_j B_j$ exactly, so
$$
 \mathbb E[f_i W]=p_i[I+\alpha L(P_i-I/d)].
$$
This is the depolarization of $d p_i P_i$ at $v=\alpha L/d$. The common parent is $W\,d\Pr(Z)$, integrating to $I$. Equivalently average the response radially with the weight $\|Z\|^2/d$ at fixed Haar direction. The parent becomes $d|\psi\rangle\langle\psi|\,d\psi$. Transposing the effects and dividing by $d$ gives the isotropic assemblage, with common hidden states $|\bar\psi\rangle\langle\bar\psi|$. Coarsening and extra depolarization are stochastic postprocessings.

## 3. Exponential bounds even after conditioning

Here is the Gaussian product inequality used twice below. For complex unit vectors $v_j$ and nonnegative $a_j$ satisfying $\sum a_jv_jv_j^*=I$, a standard complex Gaussian $G$ obeys
$$
 \mathbb E\prod_j F_j(v_j^*G)^{a_j}\le\prod_j (\mathbb E F_j(g))^{a_j}    \tag{5}
$$
for the bounded positive factors used here, with $g$ a scalar standard complex Gaussian. This is geometric Brascamp-Lieb. For completeness, realify the projections as coisometries $U_j$ onto two coordinates and rescale Gaussians to real variance one. Then $\sum a_j U_j^* U_j=I$. Replace each $F_j$ by its Ornstein-Uhlenbeck smoothing $P_t F_j$ and write $h_j=\log P_tF_j$, $H=\sum a_j h_j\circ U_j$. Differentiation of $\mathbb E e^H$ gives
$$
 \mathbb E e^H\left(\sum a_j|\nabla h_j(U_jG)|^2-|\nabla H|^2\right)\ge0
$$
by Gaussian integration by parts and the norm-one row operator with blocks $\sqrt{a_j} U_j^*$. Here $\partial_t h_j=(\Delta-x\cdot\nabla)h_j+|\nabla h_j|^2$ and the coisometries intertwine the generators. Smooth first at positive time, where all derivatives needed are bounded and the factors bounded away from zero. Take $t$ from zero to infinity by dominated convergence, using the Gaussian formula for the smoothing and null circle boundaries in the indicator factors. This proves (5).

For $N=\sum w_j{\bf1}_{X_j>L}=\mu S$, (5) with $F_j=\exp(t{\bf1}_{|g|^2>L})$ gives $\mathbb E e^{tN}\le\exp(\mu(e^t-1))$ for $t>0$. Optimizing at $t=\log(1+u)$ gives $\Pr(A)\le e^{-\mu J(u)}$. Division by $e^{-L}$ proves (2) via (4).

For (1) we avoid that division. Fix the complex coordinate $e_i^*Z=z$ with $L<|z|^2\le2L$. For $c_j=|e_i^*e_j|^2$ we have $\sum w_jc_j=1$. Removing the $e_i$ component and normalizing the remaining vectors gives a tight frame on the complement with weights $w_j(1-c_j)$, skipping zeros. The conditional probability of each exceedance obeys
$$
 p'_j\le e^{-L}+32 c_j.                                              \tag{6}
$$
Indeed write $c=c_j$. For $c\ge1/8$ the estimate is trivial. Otherwise the shifted Gaussian is $m+\sqrt{1-c}\,g$ with $a=|m|^2=c|z|^2\le L/4$. The center is inside the disk of radius $\sqrt L$, so removing the contraction can only increase the probability of escape by convexity. For the uncontracted shift the tail is
$$
 T(a)=e^{-a-L}\sum_{k\ge0}\frac{a^k}{k!}\sum_{b=0}^k\frac{L^b}{b!}.
$$
To see this, expand the two complex exponentials in the translated Gaussian density in polar coordinates, integrate the phase (only equal powers survive), then integrate each resulting gamma tail. The surviving summands are nonnegative. The series differentiates locally uniformly, giving
$$
 T'(a)=e^{-a-L}\sum_{k\ge0}\frac{a^k L^{k+1}}{k!(k+1)!}
 \le L e^{-(\sqrt L-\sqrt a)^2}\le L e^{-L/4}.
$$
The first inequality retains diagonal terms in the square of the exponential series at $\sqrt{aL}$. Hence $T(a)-e^{-L}\le 2cL^2 e^{-L/4}\le32c$ (the factor is maximized at $L=8$).

In $N$, the weights omitted by projection cost at most one pointwise. Applying (5) in the complement with the shifted indicator factors and (6) gives
$$
 \mathbb E[e^{tN}\mid z]\le\exp(t+(\mu+32)(e^t-1)).
$$
Set $u=1/L$, $t=1/(2L)$. Using $e^t-1\le t+t^2$ for $0\le t\le1$, the log of the conditional tail at $\mu(1+1/L)$ is bounded by
$$
 -\mu/(4L^2)+33/(2L)+8/L^2 \le -8\log L
$$
under (1). Among $X_i>L$ the remaining tail $X_i>2L$ has probability $e^{-L}\le L^{-8}$ for $L\ge32$. Thus $\eta=2 L^{-8}$ works, $8\epsilon\le1/L$, and $\alpha L\ge L/(1+2/L)\ge L-2$.

## Outcome spaces

For a POVM on a standard Borel space embed the space as a Borel subset of $[0,1]$. Approximate by placing the mass of each dyadic cell at a point of the cell. For each finite approximation the joint law of the Haar direction and the reported point has the same Haar marginal. A subsequence converges weakly on the compact product. Testing with a continuous scalar outcome function times each entry of $d|\psi\rangle\langle\psi|$ gives the desired depolarized operator-valued measure by uniform continuity. The trace fixes its scalar outcome marginal, so the limit is supported on the original outcome set up to a null set. Disintegrate given the Haar direction. The parent is the same for every measurement and the response kernel can be chosen separately for each.

All higher-dimensional conclusions in this file are independent of any proposed exact qutrit theorem.
