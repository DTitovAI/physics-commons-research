# A uniform PPT neighbourhood of all split subspaces and a band in a Schmidt-rank test

Denis Titov · Independent researcher · Problem 70 · Partial result

Throughout, use the notation of [Theorem 1](boundary.md). All distances are Frobenius distances on the indicated, **unnormalized** matrices. A split projector is
$$
 P=|\psi\rangle\langle\psi|+L,\qquad \psi\in S=A\otimes B,\quad
 \|\psi\|=1,\quad L\text{ a rank-three projection in }S^\perp ,
$$
where $A,B$ are any two-dimensional local planes in two qutrits. Here $L,B$ are local notation, distinct from the filters in Theorem 1. Write $\mu=10^{-6}$.

**Theorem 2.** If a Hermitian $Y$ satisfies $Y^\Gamma\succeq0$ and
$\|Y-R(P)\|_F\le\mu$ for some split $P$, then $Y$ is separable. The perturbation need not preserve the spectrum, the planes or the splitting. The same conclusion holds when $P$ is any rank-four projector with $\operatorname{dist}(P,\mathcal O)\le 9/50$.

**Corollary.** For an arbitrary rank-four projector $Q$, define
$$
 \eta_2(Q)=\max\left(0,\max_{\|z\|=1,\ \mathrm{Schmidt\ rank}(z)\le2}
 -\langle z,Q^\Gamma z\rangle\right).
$$
It is at most $1/2$. If $\eta_2(Q)\ge1/2-10^{-13}$ then $I+tQ$ is separable. Thus the exclusion of counterexamples to absolute separability on this spectrum extends beyond exact saturation. The width is conservative. Neither theorem settles Problem 70.

The old split construction at exactly $t$ is from [my earlier submission 431](https://github.com/OpenRSI-Foundation/physics-commons/issues/431). The new parts here are a quantitative polynomial remainder, a second allocation in a rotated basis to treat a missing angular variable, and control of perturbations at the singular orbit. The latter cannot be obtained by increasing $t$ at that orbit.

## 1. Perturbations near the singular orbit

First suppose $\delta=\operatorname{dist}(P,\mathcal O)\le0.18$. Use the nearest orientation and filter from Theorem 1. Denote the filtered partial transpose of $Y$ by $M=X+tE+Z$ with $\|Z\|_F\le\mu$. Then $M\succeq0$.

For $\delta\le0.008$, $\|M-X\|_F\le d=0.0103$. The lowest eigenvalue $\lambda$ of $M$ lies in $[0,d]$ by evaluating at $e$. Since $X\succeq0.84K$, a corresponding eigenvector can be scaled to $e+h$, $h\perp e$. The lower block equation gives
$\|h\|\le d/(0.84-2d)$. Write $h=|H\rangle$ and $C=(I_3+\sqrt3 H)\otimes I_3$. Then $Ce=e+h$ and $\|C-I\|_{\rm op}\le\sqrt3\,d/(0.84-2d)<0.022$. Therefore $C$ is invertible and $C^*(M-\lambda I)C$ kills $e$. Its distance from $X$ is at most
$$
 (1.022)^2(4d)+(2\cdot0.022+0.022^2)5.1 <0.294
$$
because $\|X\|_F\le\sqrt{5+4(1+t)^2}<5.1$ and $\|I_9\|_F=3$. Apply the prescribed-face ball in Theorem 1, undo the filter and add $\lambda I$.

Otherwise put $a'=e^*Me$, $b'=KMe$. On an interval $v\le\delta\le w$ set
$$
 A_0=1.28\cdot0.245\,v^2/6,\qquad J_0=1.281(0.091+1.075w^2).
$$
By the estimates there, $ta\ge A_0>\mu$ and $\|tb\|^2\le J_0ta$. In the row completion take
$$
 g'=\tfrac7{16}a'+\|b'\|^2/a'
 \le\tfrac7{16}(1.281 w^2/3+\mu)
 +\frac{(\sqrt{J_0}+\mu/\sqrt{A_0})^2}{1-\mu/A_0}.
$$
This is below $0.174$ on $[0.008,0.05]$ and $0.170$ on $[0.05,0.18]$. In both cases $1.281w+\mu<0.35(0.84-g')$. The same completion applies with lower-block perturbation $K(tE+Z)K$. This proves the second assertion of Theorem 2.

## 2. Split projectors away from the orbit

It remains to handle split $P$ at distance at least $0.18$ from $\mathcal O$. Here we prove the stronger coefficient $T=t+2\cdot10^{-6}$. This suffices since
$$
 Y=\frac tT (I+TP)+(1-t/T)I+(Y-R(P)),\qquad 1-t/T>\mu .
$$
The last two terms together are separable by the identity ball. For $\|F\|_F\le1$ Hermitian, the trace test of Theorem 1 on $I+F$ has slack $(1+\operatorname{Tr}F)^2+8-8\|F\|_F^2\ge0$.

Take unit normals $a,b$ to $A,B$. In $(A\otimes b)\oplus(a\otimes\mathbb C^3)$ write the range of $L$ in the form
$$
 \sqrt{h_i}|u_i,b\rangle+\sqrt{j_i}|a,\beta_i\rangle\quad(i=1,2),\qquad
 |a,\beta_3\rangle,\quad j_i=1-h_i.
$$
Here $(u_i)$ and $(\beta_i)$ are orthonormal bases of $A$ and Bob's space. Diagonalize the compression of $L$ to the first summand. Projecting each eigenvector into $L$ and normalizing gives the first two columns, with the remaining column entirely in the second summand. This argument works first at generic overlaps. The parametrization persists by compactness at exceptional overlaps (the maximal ranks of the two frame blocks are dense by the minor conditions). Write
$$
 z_i=|\langle b,\beta_i\rangle|^2,\quad u=z_1+z_2,\quad
 s_i=2h_i-1,\quad r=\max(|s_1|,|s_2|,u).
$$
Let $p=|\det V|$, with $V$ the two-by-two coefficient matrix of $\psi$ in orthonormal bases, and $d_\psi=\sqrt{1-2p}$. This equals the projector distance to a Bell line with the same Schmidt frames, by taking the squared overlap.

### A quantitative version of the original allocation

For $t\le y\le T$, the bottom row on $a$ has matrix
$$
 W=I+y\left(\sum_{i=1}^2 j_i|\beta_i\rangle\langle\beta_i|+|\beta_3\rangle\langle\beta_3|\right),
 \quad c=\langle b,W^{-1} b\rangle=\frac{1-u}{1+y}+\sum_{i=1}^2\frac{z_i}{1+yj_i}.
$$
Set $w_i=h_i j_i(1-z_i)$. A sufficient condition for separability of $I+yP$ is
$$
 D(y,k)=y^2c\left[\sum_i\frac{h_i j_i z_i}{1+yh_i}
       +\frac{w_1+w_2+2k\sqrt{w_1w_2}}{1-k^2}\right]\le1,\quad yp\le k\le y/2. \tag{4}
$$
Indeed assign $x_i=(1-k^2)\sqrt{w_i}/(\sqrt{w_i}+k\sqrt{w_{3-i}})$ to each row over $B$. Then $(1-x_1)(1-x_2)=k^2$. The remainder on $S$ is $\operatorname{diag}(1-x_i)\otimes I_B+y|\psi\rangle\langle\psi|$. Filtering the diagonal factor to identity gives a pure term with negative partial-transpose eigenvalue of magnitude $yp/k\le1$. This follows from the product of its two Schmidt coefficients. Hence the remainder is separable. Use positive $w_i,k$ first. At vanishing $w_i$ or $k$, approximate the parameters by generic ones with $k>0$, $k\ge yp$. The $x_i$ and nonnegative row costs have convergent subsequences since their respective totals are bounded. The limiting total cost is (4) by continuity, and the individual block inequalities pass to the limit. This argument only needs the limiting total to be at most one.

Specifically, on the two rows $(u_i,a)$ use the block
$$
 \begin{pmatrix}
 (1+yh_i)|b\rangle\langle b|+x_i I_B & y|b\rangle\langle c_i|\\
 y|c_i\rangle\langle b| & f_i W
 \end{pmatrix},\qquad c_i=\sqrt{h_i j_i}\,\beta_i .
$$
Here $I_B$ acts as zero on $b$. Schur complements before and after transposing Alice require respectively
$$
 f_i\ge\frac{y^2h_i j_i}{(1+yh_i)(1+yj_i)},\qquad
 f_i\ge y^2 c h_i j_i\left(\frac{z_i}{1+yh_i}+\frac{1-z_i}{x_i}\right).
$$
The second right side dominates the first. In fact their ratio is bounded below for $v=1-z_i$ by
$(1-vyh_i/(1+y))(1+v((1+yh_i)/x_i-1))$ using the formula for $c$. This concave polynomial in $v$ is at least one at both endpoints, since $(1+yh_i)(1+yj_i)\ge1+y$. Take $f_i$ equal to the second bound. Their sum is (4). Each block is PPT in two by three and hence separable. The remaining fraction of $W$ on $a$ is separable as well. At $k=0$ the pure projector is a product, so the top remainder is separable directly.

### Uniform polynomial margin

At $y=t$, $k=t/2$ we have
$$
 D(t,t/2)\le1-r^2/40.                                                   \tag{5}
$$
Here is an exact finite certificate, extending the earlier non-strict test. Define
$$
 A_i=1+th_i,\ B_i=1+tj_i,\ A_*=A_1A_2,\ D_*=(1+t)B_1 B_2,\ C_*=D_*c,\ 
 E_*=h_1j_1 z_1 A_2+h_2j_2 z_2 A_1 .
$$
Using $c$ at $y=t$, clear denominators in (5) and set
$$
 G=(1-k^2)((1-r^2/40)D_*A_*-t^2 C_* E_*)-t^2 C_* A_*(w_1+w_2),\qquad
 F=G^2-(2kt^2 C_* A_*)^2 w_1w_2 .
$$
It suffices to check $G\ge0,F\ge0$. In [the certificate](slack.py), $\omega=2t$ satisfies $\omega^2=\omega+4$. The cleared polynomials are $40\cdot2^{19}G$ and $40^2\cdot2^{38}F$. Choose the largest of $|s_1|,|s_2|,u$ and both signs for each $s_i$. On each of these 12 charts write the other two nonnegative coordinates as $r v,r w$ and put $z_1=u\beta,z_2=u(1-\beta)$. All four parameters $r,v,w,\beta$ range over $[0,1]$. The second polynomial is divisible by $r^2$ on every chart. After this division the 5,940 coefficients of the first polynomial and the 51,300 coefficients of the second in the tensor Bernstein basis, counted across all charts, are strictly positive. The program checks every coefficient in the real embedding of $\mathbb Z[\omega]$ using integer arithmetic. On an axis of degree $n$ it takes power coefficients $a_i$ to $\sum_{i=0}^j a_i\binom ji/\binom ni$ at index $j$, multiplied by $n!$ for integrality. These basis polynomials are nonnegative and sum to one on the closed cube. Multiplying back by $r^2$ includes $r=0$.

For $k=y\alpha$ with $0\le\alpha\le1/2$, $D(y,y\alpha)$ grows at most by the factor $\exp(4(y-t))$. All inverse linear factors decrease, the numerator with the square root has logarithmic derivative at most $1/2$ unless identically zero, and
$$
 2/y+1/2+\frac{y/2}{1-y^2/4}<4
$$
on $[t,T]$. If $r\ge0.02$, (5) thus gives (4) at $T$ with $k=T/2$, since $\exp(4(T-t))\le1/(1-8\cdot10^{-6})$.

When $r\le0.02$, $w_i>0.24$. If $d_\psi\ge0.01$, decreasing $k$ from $t/2$ to $tp$ at $y=t$ saves at least
$$
 (t/2)d_\psi^2\,t^2 c\cdot 2\sqrt{w_1w_2}>0.2 d_\psi^2
$$
by using just the increase of the numerator with $k$ and $c\ge1/(1+t)$. Again (4) follows at $T$, now with $k=Tp$.

## 3. Recovering slack by changing the two rows

We are left with $r\le0.02$ and $d_\psi\le0.01$. These parameters alone do not detect a mismatch in the directions of the two parts of $P$.

Let $C:A\to B$ map $u_i$ to $\Pi_B c_i$, with $\Pi_B$ projection onto $B$. Let $Y_0$ be its unitary polar factor. The map with columns $\Pi_B\beta_i$ has singular values $1,\sqrt{1-u}$ by its Gram matrix. Since $2\sqrt{h_i j_i}=\sqrt{1-s_i^2}$,
$$
 \|2C-Y_0\|_{\rm op}\le 1-\sqrt{(1-r^2)(1-u)}<0.0103,\qquad
 2\|C\|_*\ge\sqrt{1-r^2}(1+\sqrt{1-u}),
$$
where $\|\cdot\|_*$ denotes the sum of singular values. The latter follows by bounding the inverse of the diagonal scaling in operator norm.

Let $L_0$ project onto $|a,b\rangle$ and the graph of $Y_0$, spanned by $(|v,b\rangle+|a,Y_0v\rangle)/\sqrt2$ for $v\in A$. With $m=\langle a,b|L|a,b\rangle=1-\sum h_i z_i$ (sum over the first two indices), taking the trace of $LL_0$ gives
$$
 \|L-L_0\|_F^2=3-m-2\|C\|_* \le 2+0.51 u-\sqrt{1-r^2}(1+\sqrt{1-u})<0.021.
$$
Identify Bob's plane with Alice's by $J=-Y_0$. Write $w_0$ for the singlet in these matched bases. Then $|w_0\rangle\langle w_0|+L_0$ belongs to $\mathcal O$, with $a,b$ the third basis vectors. Let $w$ be the Bell vector with the Schmidt frames of $\psi$. With $\rho$ denoting projector distance, orthogonality of $S$ and $S^\perp$ gives
$$
 \rho(w,w_0)\ge\sqrt{0.18^2-0.021}-0.01>0.096.                         \tag{6}
$$

Write $w=(I\otimes U)w_0$ for a unitary $U$ on $B$. Choose an orthonormal basis $v_i$ in $A$ so both $Jv_i$ have equal squared overlaps with the two eigenvectors of $U$. Thus $\langle Jv_i,UJv_i\rangle=\operatorname{Tr}(U)/2$. Rotate the rows to this basis. Let $c'_i$ denote the image of $v_i$ by the map taking $u_i$ to $c_i$, and let $p_i=Cv_i/\|Cv_i\|$. Then $\|p_i-Y_0v_i\|<0.021$ by the first polar estimate and normalization.

On $S$, the negative eigenvector of the partial transpose **on Alice** of $|\psi\rangle\langle\psi|$ is the same as for $|w\rangle\langle w|$. This follows in Schmidt frames from the negative eigenvector in the off-diagonal two-by-two block. In the matched bases it is, up to phase,
$$
 \chi=\tfrac1{\sqrt2}\sum_i \bar v_i\otimes UJv_i .
$$
For $\Pi=\sum_i|\bar v_i,p_i\rangle\langle\bar v_i,p_i|$, put $\tau=\|\Pi\chi\|^2$. Replacing $p_i$ by $Jv_i$ changes $\Pi$ in operator norm by less than $0.021$ because the two Alice rows are orthogonal and signs of the rays do not matter. The corresponding squared projection of $\chi$ is $|\operatorname{Tr}(U)/2|^2=|\langle w_0,w\rangle|^2$. Hence
$$
 \sqrt{1-\tau}\ge \rho(w,w_0)/\sqrt2-0.021>0.046,\qquad 1-\tau>0.002.    \tag{7}
$$

Set
$$
 k=T/2,\quad \ell=0.49 T,\quad x=1-k+0.0005,\qquad D_0=1+\ell.
$$
Reserve $x|v_i,p_i\rangle\langle v_i,p_i|$ for each of the two row blocks. The remaining operator on $S$ is positive since $x<1$. Its partial transpose on Alice is bounded below by
$$
 (1+\ell)I-x\Pi-(k+\ell)|\chi\rangle\langle\chi|.
$$
Indeed the smaller squared Schmidt coefficient of $\psi$ is $(1-d_\psi\sqrt{2-d_\psi^2})/2>0.49$. The rank-one subtraction test is
$$
 (k+\ell)\left(\frac{\tau}{1+\ell-x}+\frac{1-\tau}{1+\ell}\right)\le1
 \quad\Longleftrightarrow\quad
 x\le\frac{(1+\ell)(1-k)}{1-k+(k+\ell)\tau}.
$$
The right side exceeds $1-k$ by at least $(1-k)(k+\ell)(1-\tau)/(1+\ell)>0.0005$ using (7). Thus the remainder on $S$ is separable.

For the two blocks use the new Alice rows $v_i,a$, top $D_0 |b\rangle\langle b|+x|p_i\rangle\langle p_i|$, off-diagonal $T|b\rangle\langle c'_i|$ and bottom $f_i W$ at $y=T$. The excess top matrix on $A\otimes b$ is positive and separable since $h_i\ge0.49$. The off-diagonal blocks sum to the original ones by the unitary basis change. The transpose test requires
$$
 f_i=T^2c\left(\|C v_i\|^2/x+|\langle b,c'_i\rangle|^2/D_0\right)
$$
or larger. This follows by inverting the top on its support, which contains $c'_i$. This value also suffices before transpose since
$$
 T^2\langle c'_i,W^{-1}c'_i\rangle/D_0
 \le T^2/(4D_0)<T^2(1-r^2)(1-u)/(4(1+T)x)\le f_i.
$$
Their total cost satisfies
$$
 \sum f_i\le
 \left(1+\frac{0.51T}{D_0}u\right)\frac{T^2}{1+T}
 \left(\frac{2-u}{4x}+\frac{u}{4D_0}\right)<1.
$$
Here $\sum\|Cv_i\|^2=\sum h_i j_i(1-z_i)$ and $\sum |\langle b,c'_i\rangle|^2=\sum h_i j_i z_i$. For the last strict inequality factor out $T^2/(2(1+T)x)<0.999$ and drop the nonpositive quadratic in $u$. The linear coefficient is $0.51T/D_0-1/2+x/(2D_0)<0.013$. Apply the two-by-three PPT criterion again. This finishes Theorem 2. The rational checks of all margins are in [limits.py](limits.py).

## 4. Removing the exact saturation hypothesis

For completeness, $R(Q)^\Gamma\succeq0$ at every orientation. For a unit vector with Schmidt coefficients $a_1\ge a_2\ge a_3\ge0$, the sum of the four smallest eigenvalues of the partially transposed pure projector is
$-\sum_{i<j}a_i a_j+a_3^2$. This follows by diagonalizing the diagonal rays and the three exchange blocks, including zero singular values. The negative of this sum is bounded by $1/t$ since the symmetric matrix with diagonal $(0,0,-1)$ and all off-diagonals $1/2$ has largest eigenvalue $(\sqrt{17}-1)/4$. A rank-four orthogonal projector has expectation trace at least the sum of these four smallest eigenvalues. Testing on all vectors proves the assertion.

For $\eta_2$, take a maximizing $z$ with nonzero Schmidt coefficients $\alpha\ge\beta$, and put $\epsilon=10^{-13}$. The assumption excludes product vectors. The transpose of its pure projector has one negative eigenvalue $-\alpha\beta$ with Bell eigenvector $w$ and three positive eigenvalues $\alpha^2,\beta^2,\alpha\beta$ on the complementary lines of a product plane $S$ of dimension two by two (conjugate the second Schmidt frame). It vanishes on $S^\perp$. Hence $\eta_2\le1/2$ and
$$
 1/2-\alpha\beta+\alpha\beta(1-\langle w,Qw\rangle)
  +\beta^2\operatorname{Tr}((\Pi_S-|w\rangle\langle w|)Q)\le\epsilon .
$$
In particular $\beta^2\ge1/2-\sqrt\epsilon$. Let $L$ project onto the three largest eigendirections of the compression of $Q$ to $S^\perp$. Its fourth eigenvalue, counting zeros, is at most $1-\langle w,Qw\rangle$. Indeed the top four eigenvalues equal the eigenvalues of $Q\Pi_{S^\perp}Q$ restricted to $\operatorname{ran}Q$, by squared singular values. Test the minimum on $Qw/\|Qw\|$ and use $\Pi_S\succeq|w\rangle\langle w|$. Thus for $P=|w\rangle\langle w|+L$,
$$
 \|P-Q\|_F^2=2(4-\operatorname{Tr}PQ)\le\frac{2\epsilon}{1/2-\sqrt\epsilon}.
$$
It follows that $\|R(P)-R(Q)\|_F<10^{-6}$. Apply Theorem 2. The same argument at zero defect gives the exact split and does not claim any converse away from saturation.

The enlarged test applies to a strict superset of the exact-saturation locus. For instance a generic small perturbation of a split with a Bell line need not admit any split. To check this without genericity assumptions on eigenvectors, the real dimension of the family of all split projectors is at most $4+4+6+12=26$ from the two local planes, the line and the three-plane in dimension five. This compact smooth parameter bundle maps into the real 40-dimensional complex Grassmannian of four-planes in dimension nine. Its image has empty interior by Sard's theorem. The continuous maximum $\eta_2$ admits an open neighbourhood of any saturating point inside the new band. One can start far from $\mathcal O$, for example with a Bell line in the upper corner and $L=|3\rangle\langle3|\otimes I_3$. Its Alice partial trace has spectrum $(3,1/2,1/2)$ instead of $(2,1,1)$ on $\mathcal O$, giving distance at least $1/\sqrt{2}$ by the Frobenius bound $\|\operatorname{Tr}_B H\|_F\le\sqrt3\|H\|_F$ and eigenvalue comparison. No claim about disjointness from other sufficient tests is made.
