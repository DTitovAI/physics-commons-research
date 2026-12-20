# Exact finite pairing at the three-particle cut above a constant threshold

Denis Titov · Independent researcher · [PC-90472](https://github.com/OpenRSI-Foundation/physics-commons/issues/3695)

## 1. Result

Set $p=n-1,\ q=m-n+1,\ D=p+q-1,\ R=pq/D$ so $p,q\ge2$. Write $L_f$ for exterior multiplication by $f$, $A_f=L_f^*$, and use orthonormal ordered determinants. On a space of dimension $2(p+q)$ set
$$
 \lambda=\max_{\|X\|=\|Y\|=1}\|X\wedge Y\|^2,\qquad
 \deg X=3,\quad \deg Y=2p-1 .
$$
Maximizing the absolute overlap with a unit output first gives exactly the maximum over states of the largest eigenvalue in the question. The convention for complex conjugation of the matrix of coefficients does not affect this maximum.

**Theorem.** For arbitrary complex forms,
$$
 R\le \lambda\le \min\{R-q/D+3/2,\ \max(R,3+\sqrt2)\}.
$$
In particular the proposed finite value is exact whenever $R\ge 3+\sqrt2$, and also when $q=2$. If $R\ge 3+\sqrt2$, **every** maximizing three-form has a fully occupied orbital. This includes, for instance, all $p,q\ge9$ and for each fixed $p\ge5$ all sufficiently large $q$. This does not decide all the smaller cases.

[Reuvers, arXiv:2612.22877v1](https://arxiv.org/abs/2612.22877v1), Theorem 8 and Appendix D.6, gives the leading result with an $O(\sqrt n)$ error and the odd-cut example. The input used below is instead the quadratic maximum-overlap inequality of his Lemma III.3. We retain the individual fluctuations and combine the resulting operator bounds with two **different** residual sectors at an extremum. All constants below are in the unnormalized exterior convention.

## 2. A simultaneous bound at a Gaussian of maximal overlap

For a unit three-form $h$ let $h_i=A_{e_i}h$ and put
$$
 H_h=A_h L_h+L_h A_h
     =I-d\Gamma(\rho_h)+\sum_i L_{h_i}A_{h_i}.                 \tag{1}
$$
Here $\rho_h$ is the one-body density (trace three), and $d\Gamma$ is the sum of a one-body operator over particles. The identity follows by moving annihilators past creators with the canonical anticommutation relations. In a product of two ordered triples the term without contractions cancels, three contractions give the scalar, two contractions give the negative one-body lift and one contraction gives the positive pair lift. Equivalently the contraction matrices in degrees one and two are the two Gram matrices of the map $e\mapsto A_e h$ (antilinear in $e$, with the corresponding conjugation on its input). In particular
$$
 F_h=\sum_i |h_i\rangle\langle h_i|,\quad
 \|F_h\|=\|\rho_h\|\le1 ,
$$
since occupation of a unit orbital is at most one.

On a fixed particle sector let $r_*$ be any bound on $\|\alpha\|^2$ for pure fermionic Gaussian states of the same parity and with that mean particle number. The pair amplitude convention is $\langle f,\alpha\rangle=\langle A_f\rangle$ for two-forms $f$. We claim
$$
 \begin{split}
 H_h &\le \|\rho_h\|\,r_*+3/2,\\
 H_h+L_g A_g &\le r_*+C,\qquad C=3/2+(1+\sqrt2)/2,               \tag{2}
 \end{split}
$$
where the second line assumes $g$ is a unit pair orthogonal to every $h_i$. Inequalities with numbers on the right denote scalar operator bounds on that sector.

Take a top unit eigenvector $\psi$ of the respective left side. Choose a normalized pure Gaussian $\phi$ of the same parity maximizing its absolute overlap, with phase giving $\eta=\langle\psi,\phi\rangle>0$. Such states include the Slater basis and form a compact set up to phase. Write $\widehat B=B-\langle B\rangle_\phi$. For quadratic operators $B,E$ we use
$$
 \langle\psi,\widehat B\phi\rangle=0,\qquad
 |\langle\psi-\eta\phi,\widehat B\widehat E\phi\rangle|
 \le\eta\|\widehat B\phi\|\,\|\widehat E\phi\| .
$$
These are Lemma III.3(i),(ii) of Reuvers. To recall the argument, test maximality on the normalized Gaussian curve proportional to
$\exp(t\widehat B)\exp(s\widehat E)\phi$. The linear terms vanish by varying the phases. If $S$ is the degree-two part of the unnormalized curve, the common phase variation gives
$2|\langle\psi-\eta\phi,S\rangle|\le\eta\|(t\widehat B+s\widehat E)\phi\|^2$.
Subtract at $(t,s)=(r,\pm1/r)$ and minimize over positive $r$. The first identity applied to particle number fixes its Gaussian mean to the sector number.

Diagonalize the Gaussian one-body density $P$ with occupations $z_i$. For a pair $f=\sum_{j<k}f_{jk}e_j\wedge e_k$ set
$$
 b_f^2=\sum_{j<k}|f_{jk}|^2 z_jz_k,\qquad
 c_f^2=\sum_{j<k}|f_{jk}|^2(1-z_j)(1-z_k).
$$
Wick contraction gives these as the squared norms of $\widehat A_f\phi,\widehat L_f\phi$ respectively. Indeed the anomalous pairing in the four-point function contributes just $|\langle f,\alpha\rangle|^2$ and cancels on centering. Expanding $L_f A_f$ about the two means, the real part of its transition element $\langle\psi,L_f A_f\phi\rangle/\eta$ is therefore at most
$$
 |\langle f,\alpha\rangle|^2+b_f^2+b_fc_f.                   \tag{3}
$$
We apply the estimate to the **sum** at the same $\phi$. The scalar and one-body terms in (1) contribute their Gaussian values exactly. For the pair amplitude contribution use $F_h\le\|\rho_h\|I$, or $F_h+|g\rangle\langle g|\le I$ by orthogonality. For $g$ alone the last two terms of (3) are at most $(1+\sqrt2)/2$, by $b_g^2+c_g^2\le1$ and the largest eigenvalue of the quadratic form $b^2+bc$.

For each $h_i$ put $t_i=(9-8z_i)/3,\ s_i=(1+8z_i)/3$. Since $t_i s_i\ge1$, use $2b_{h_i}c_{h_i}\le t_i b_{h_i}^2+s_i c_{h_i}^2$. The contribution beyond the pair amplitude for (1) is then at most the average, weighted by $|h_{ijk}|^2$ over unordered triples, of
$$
 1-\sum_{\rm cyc} z_i +\sum_{\rm cyc}z_jz_k
 +\tfrac12\sum_{\rm cyc}\left(t_i z_j z_k+s_i(1-z_j)(1-z_k)\right)=\tfrac32 .
$$
Both sides are separately affine and agree at all eight vertices of the cube. This proves (2).

For clarity, the Gaussian facts used here are the pure-state canonical pair decomposition and Wick rule, as in Appendix A of Reuvers. In the decomposition the fractional occupations occur in pairs, fully occupied modes carry the parity, and $2\|\alpha\|^2=\operatorname{Tr}(P-P^2)$. After removing any forced zeros and ones, if the remaining dimension is $l$ and occupation sum $s$, we may thus take $r_*=s(l-s)/(2l)$ by Cauchy–Schwarz.

## 3. What a three-form with no occupied factor would have to satisfy

Choose maximizing $X,Y$ and set $\Psi=X\wedge Y/\sqrt\lambda$. Compactness gives a maximizer and $\lambda\ge1$ by disjoint determinants. Write $a=\|\rho_X\|>0$. On $Y$ the dimension is even and the particle number $2p-1$ is odd, forcing both a filled and an empty Gaussian orbital. Removing them leaves $l=2D,\ s=2(p-1)$. Hence
$$
 \lambda\le \langle Y,H_XY\rangle\le a(R-q/D)+3/2.           \tag{4}
$$

Suppose $a<1$. Take a top natural orbital $e$ of $X$ and put $d=1-a$. On $K=e^\perp$ write
$$
 X=\sqrt a\,e\wedge g+\sqrt d\,h,\quad
 \Psi=e\wedge U+W,\quad Y=V+e\wedge T .
$$
Both $g,h$ are unit forms, of degrees two and three. For $f\perp e$, the vanishing off-diagonal occupation $\langle A_e X,A_f X\rangle=0$ gives $g\perp A_f h$. Put $u=\|U\|^2,\ v=\|V\|^2$.

The three unit factors maximize $\operatorname{Re}\langle\Psi,X\wedge Y\rangle$. With two fixed, the linear functional on the third has norm $\sqrt\lambda$ and the indicated maximizing direction. Thus
$$
 \sqrt\lambda\,\Psi=L_XY,\quad \sqrt\lambda\,Y=A_X\Psi,\quad
 \langle\Psi,(e\wedge g)\wedge Y\rangle=\sqrt{a\lambda}.
$$
In particular $\langle U,L_g V\rangle=\sqrt{a\lambda}$. Occupation is additive in this transition. Indeed, for the projection $N_e=L_e A_e$, apply
$N_e(X\wedge Y)=(N_e X)\wedge Y+X\wedge(N_e Y)$
and pair with $\Psi$ using the maximizing linear functionals. This gives $u=a+1-v$, so $u+v=1+a$ and $u,v\ge a$. The empty component of the first singular equation and occupied component of the second give
$$
 \sqrt\lambda\,W=\sqrt d\,L_hV,\qquad
 \sqrt\lambda\,T=-\sqrt d\,A_hU .
$$
Since $\|W\|^2+\|T\|^2=d$, division by $d>0$ yields
$$
 \lambda=\|L_h V\|^2+\|A_h U\|^2,\qquad
 \|L_g V\|^2+\|A_g U\|^2\ge a\lambda(1/u+1/v).             \tag{5}
$$
The second assertion follows by applying Cauchy–Schwarz in both directions to the same overlap.

On $U$ in dimension $2D+1$ at particle number $2p+1$, remove one forced filled Gaussian orbital to take $r_*=p(q-1)/D=R-p/D$. Thus (2) bounds $\|A_hU\|^2+\|A_gU\|^2$ by $u(R-p/D+C)$. On $V$ use particle-hole conjugation in $K$. It exchanges creators and annihilators, reversing the order up to degree-dependent signs, and sends the sector of $2p-1$ particles to $2q$ particles. For instance an antiunitary sending vacuum to the filled vector and $L_{e_i}$ to $A_{e_i}$ has this property by the anticommutation relations. Both forms keep their orthogonality condition. Now there is a forced empty Gaussian orbital, giving $r_*=q(p-1)/D=R-q/D$. The bound on $\|L_hV\|^2+\|L_gV\|^2$ is $v(R-q/D+C)$.

Adding and using (5), $\lambda\ge R$ (shown below), $up+vq\ge a(p+q)>aD$ and $1/u+1/v\ge4/(1+a)$, gives
$$
 \lambda\left(1+\frac{4a}{1+a}\right)<(1+a)(\lambda+C)-a .
$$
For $x=a/(1+a)$ this means $\lambda(3x-4x^2)+x<C$. If $\lambda\ge3$, (4) implies $a\ge1/2$, so $1/3\le x\le1/2$. The concave left side is at least the smaller endpoint value, namely $(\lambda+1)/2$ since $5\lambda/9+1/3\ge(\lambda+1)/2$. Thus $\lambda<2C-1=3+\sqrt2$ whenever $a<1$, also true if $\lambda<3$.

## 4. The occupied factor and the exact ordinary pair bound

For a unit pair on $M$ canonical pair modes, acting on $k$ occupied pairs without singles, the squared norm of pair annihilation is at most
$$
 B(M,k)=k(M-k+1)/M.
$$
Here is a direct verification. Unitary skew normal form writes a two-form as a sum of disjoint orthonormal pair determinants with squared coefficients summing to one. Pair operators on different modes commute. Split off the last mode of squared coefficient $t$ and order both sectors by last mode empty, then full. By induction and the triangle inequality the block lengths are bounded by the action of
$$
 \begin{pmatrix}
 \sqrt{(1-t)A}&\sqrt t\\0&\sqrt{(1-t)B}
 \end{pmatrix},\qquad
 A=B(M-1,k),\quad B=B(M-1,k-1).
$$
For $1<k<M$ the target $b=B(M,k)$ satisfies $b\ge A$ and the determinant of $bI$ minus the Gram matrix is $AB(t-1/M)^2$. The first diagonal entry is positive, proving the bound. The outer cases $k=1,M$ have norm one, and $k=0$ gives zero. Equal coefficients on all modes and the normalized sum of $k$-subsets give equality by counting the preimages of a $(k-1)$-subset. This is the ordinary Yang pairing estimate in the needed normalization.

If $a=1$ then $X=e\wedge g$. The operator $A_X$ first removes $e$ and then annihilates $g$ on $2p+1$ particles in $2D+1$ dimensions. Pad the skew normal form with zero coefficients, including one unpaired orbital. Each pattern of singly occupied modes and occupation of the unpaired orbital is preserved under pair annihilation. There is at least one single particle, so in the remaining $M$ usable pairs the number $k$ of occupied pairs is at most $p$. There are only $2(q-1)$ unoccupied orbitals in total, so $M-k\le q-1$. Restricting coefficients to usable modes only decreases their norm. For $k\ge1$, $k(l+1)/(k+l)$ is nondecreasing in $k,l$ for $l\ge0$, giving the upper bound $R$. The uniform pair on $D$ modes with the unpaired orbital occupied and $p$ pairs realizes $R$ after adjoining $e$ to the output. This proves the lower bound independently of the preceding extremum argument.

If $q=2$, particle-hole duality on the full space exchanges the output with a two-form in the trilinear maximum. Equivalently maximize the absolute top-degree coefficient of $X\wedge Y\wedge Z$ for a unit two-form $Z$. Maximizing first over $Y$ gives $\|Z\wedge X\|$. Apply pair annihilation on five particles in $2(p+2)$ dimensions. There is a single, so $k\le2$ and $M-k\le p-1$. The same bound gives $2p/(p+1)=R$. Together with (4) and the mixed case this proves the theorem.
