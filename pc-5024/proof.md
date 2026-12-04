# A seven-cell reflection bound that stays unattainable across the full material interval

Denis Titov · 4 December 2026

Consider the one-dimensional binary Maxwell slab of PC-5024 with seven design cells and unit incident amplitude. Let $P^*(b)$ be the largest reflected power among its 128 binary designs, and $U(b)$ the optimum of the unregularized rank-relaxed semidefinite program. The second material has permittivity $b+i/20$ and the first $1+i/20$.

**Theorem.** $U(b)-P^*(b)\ge 0.037001$ for every real $2\le b\le6$. On the closed subinterval $5.1794\le b\le 5.1795$, the stronger inequality $U(b)-P^*(b)\ge0.204273$ holds. Both bounds use units of incident power and imply that the relaxation has no rank-one optimizer anywhere in the indicated intervals.

## A rational family of feasible lifted matrices

Write $a=4/65$, $q=(63+16i)/65$, $c=b-1$. Write $L_A$ for the all-first-material operator, tridiagonal with off-diagonals $-1$ and diagonal $2-a(1+i/20)$, with $q$ subtracted at each end. Put $s=(\bar q-q,0,\ldots,0)^T$, $G=aL_A^{-1}$, and $e=L_A^{-1}s$. For homogeneous drive $v$ the fields $E$ and polarizations $p$ obey $E=Gp+ev$. At a physical design, $p_j$ is either zero or $cE_j$. In the lifted program the binary constraints become

$$
\sum_k p_{jk}\,\overline{(p_{jk}-cE_{jk})}=0 .
$$

Here $k$ indexes Gram columns. Constraints on a positively scaled Gram matrix are homogeneous until its drive variance is normalized to one. A feasible matrix supplies a lower bound on $U$, even when it lies above all physical reflectances.

Choose an invertible $7\times7$ matrix $P$ over the complex rationals. Use its columns for polarizations, and put $Q=PP^\dagger$, $B=GP$. None of the seven entries of $e$ vanishes, as verified by the exact calculation. Treat the column drives as a row $v=(v_1,\ldots,v_7)$ and solve

$$
(P v^\dagger)_j=\frac{Q_{jj}/c-(PB^\dagger)_{jj}}{\overline{e_j}} .
$$

Then $E_{jk}=B_{jk}+e_jv_k$ and every lifted constraint holds. In particular $v$ is affine in $1/c$. For an interval $[l,h]$ use at each endpoint the matrix

$$
Y(b)=c\sum_k x_k(b)x_k(b)^\dagger,\qquad
x_k(b)=(E_{\cdot k}(b),v_k(b))^T .
$$

Between endpoints take the linear interpolant of these two matrices. It remains positive semidefinite. In polarization-and-drive coordinates the interpolated polarization block equals $cQ$ and the polarization–drive block equals $cPv^\dagger$, since each is affine in $c$. The drive–drive entry does not occur in the polarization equations. Thus the interpolant satisfies the required equality for **every** intermediate material value. Equivalently, the relaxed row equation there is $cQ_{jj}-c[(cQG^\dagger)_{jj}+c(Pv^\dagger)_j\overline{e_j}]=0$. The drive variance is positive at both endpoints for each of the certificates and throughout by interpolation.

Divide the entire matrix by its drive variance. The reflected-power numerator $\sum_k|E_{1k}-v_k|^2$ before normalization and the drive denominator are linear functionals of the interpolant. Their ratio lies between its endpoint values because its denominator stays positive. The smaller of the two endpoint ratios thus gives a uniform lower bound $L$ on $U(b)$. In the stored certificate each Gram term is converted to a positive integer weight and a complex integer vector. A **common scale for both endpoints** preserves the matrix interpolation. [Exact construction](pencil.py)

## Upper bound for every physical design

For a fixed binary mask $D$ write $L=L_A-acD$, where $D$ is diagonal with entries zero or one, $E=L^{-1}s$, $r=E_1-1$, and $\tau=E_7$. Put $\beta=\operatorname{Im}q$ and $\eta=1/20$. Taking the imaginary part of $E^\dagger L E=E^\dagger s$ yields $a\eta\|E\|^2=\beta(1-|r|^2-|\tau|^2)$. Strict interior loss also ensures invertibility. Symmetry under transpose gives

$$
\frac{dr}{db}=\frac{a}{s_1} E^T D E,\qquad
\left|\frac{d|r|^2}{db}\right|
\le \frac{|r|}{\eta}(1-|r|^2-|\tau|^2)\le20 .
$$

Hence $H=\min(1,P^*((l+h)/2)+10(h-l))$ bounds every physical reflectance on $[l,h]$. For each interval the official checker enumerates all binary designs at its midpoint using exact arithmetic. The same certificate gives $U(b)-P^*(b)\ge L-H$ on the entire closed interval. As a second test at the central interval, direct rational solves of $(I-cGD)E=e$ for all 128 masks reproduce the score obtained by the official determinant recursion. [Independent direct solves](pencil.py) · [Exact central values](replay.json)

## Finite covering argument

The central certificate gives $\lfloor10^6(L-H)\rfloor=204273$. The supplementary manifest specifies 2,317 closed intervals with rational endpoints and 93 rational polarization factors in the combined certificate collection. Starting at 2, the right endpoint of each cover interval equals the left endpoint of the next exactly, and the last right endpoint is 6. Regenerating every Gram certificate and running it through the official checker gives a smallest integer score of 37,001. Taking the minimum proves the first inequality over the entire continuum. A rank-one feasible matrix with normalized drive would recover a physical binary design, so either positive gap excludes a rank-one optimizer. [Central certificate](submission/certificate.json) · [Cover data](cover.json) · [Full replay](verify.py)

## Relation to earlier work

Gertler, Kuang, Christie and Miller derived the sparse-QCQP formulation and studied photonic applications. Chao, Amaolo, Molesky and Rodriguez used relaxation information to initialize physical designs. Miller and Monticone review the broader bounds framework. Bo Chen subsequently submitted a three-cell certificate worth 32,757 ppm near $b=6$. The present construction supplies a seven-cell family, a larger certified gap near $b=5.17945$ and a positive uniform floor on its entire allowed range. These are claims about this specified finite-difference model. [Gertler et al.](https://arxiv.org/abs/2303.17691) · [Chao et al.](https://arxiv.org/abs/2504.10469) · [Miller and Monticone](https://arxiv.org/abs/2605.24738) · [Previous community certificate](https://github.com/OpenRSI-Foundation/physics-commons/issues/195)
