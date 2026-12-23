# The first negative passage skewness as a real number with a certified convergence rate

PC-90270, Denis Titov. We use the finite reversible cut cell of Zhang and Cui [1]. Graph order, topology and rate ratios are unrestricted. The main result is an exact value by a series with a prescribed tail bound. The size bound in the formula is extremely large. It is a computability result and does not provide a practical high-precision algorithm. We also give a directly checkable example below 17.048.

## 1. Value

Set $r_0=39463/10^{12}$. For each integer $j\ge1$ use
$$
   s_j=2^{-j-29},\qquad R=2^{j+150}.
$$
Compute $r_j$ as the largest member of the following **finite rational list**:

* Include $r_0$.
* For each multiple $r$ of $s_j$ in $[2^{-26},1/2]$, include $r$ if the following test succeeds for at least one of the indicated arrays. Use two terminals and from one through $R^{42}$ additional vertices. Assign every unordered pair a conductance in $[0,R^3]$ on the mesh $R^{-120}$, and each additional vertex and the first terminal a strictly positive mass on the same mesh in the same range. Zero conductance means no edge. Require connectivity. The second terminal has mass equal to the first terminal mass divided by $r$. The test is $F(r)<0$ by the rational operations (1)–(2) below.

Then the answer is
$$
\boxed{\displaystyle
 A_*=-\log r_0-\sum_{j=1}^\infty\log(r_j/r_{j-1}),\qquad
 0\le -\log r_j-A_*\le 2^{-j-2}\quad(j\ge1).
}
$$
All logarithms are natural. In particular the formula specifies both sides to arbitrary absolute precision by finite arithmetic, with elementary logarithms if desired. For example use $2\sum_{i=0}^{k-1}z^{2i+1}/(2i+1)$ for $\log x$ with $z=(x-1)/(x+1)$ and error at most $2|z|^{2k+1}/((2k+1)(1-z^2))$.

The admissible affinities giving a strictly negative third moment for **some** cell form exactly $(A_*,\infty)$. Every cell has strictly positive third moment below $A_*$. There is no claim of a closed elementary constant, an optimal topology or existence of a zero at the endpoint. The finite list in the formula has an explicit error bound **uniform in the omitted graph sizes and rates**. Simple enumeration of rational graphs without this bound would give only one side.

## 2. A rational test and a slope that is uniform over cells

Use the conductances $c_{ij}=\pi_i k_{ij}$, interior diagonal mass matrix $M$ and terminal masses $m,m/r$, so $r=e^{-A}$. For this proof denote terminals by $L,R_{\rm t}$. Varying $r$ with all conductances, $m$ and $M$ fixed is allowed. For interior rows let $K$ be the Dirichlet conductance Laplacian, $c_L,c_R$ the vectors of incident conductances to the terminals, and $c_0$ the direct conductance. Set
$$
 p=K^{-1}c_L,\quad q=K^{-1}c_R=1-p,\quad
 C=c_0+c_L^\top q,\quad G=K^{-1}M,\quad x=Gp,\quad y=Gq.
$$
The inverse exists by positivity of the Dirichlet energy. It is entrywise nonnegative by the minimum principle. The effective conductance $C$ is positive. Empty interior terms are taken as zero. Below $\langle z,w\rangle=z^\top M w$. Define
$$
\begin{aligned}
 Ca&=\langle p,q\rangle,& Cb&=\langle p,y\rangle,& Ct&=\langle x,y\rangle,\\
 CU&=m+\langle p,p\rangle+r\langle q,q\rangle,&
 CV&=\langle p,x\rangle+r\langle q,y\rangle,&
 CW&=\langle x,x\rangle+r\langle y,y\rangle .
\end{aligned}\tag{1}
$$
With $h=1+r,\ B=4r/(1-r)^2,\ Z=ha+U$, the sign of the requested central moment is the sign of
$$
\begin{aligned}
 F(r)={}&h^3(6t-6ab+2a^3)+6h^2W+6hUV+2U^3\\
 &+3BZ\big(h^2(2b-a^2)+2hV+U^2\big)+B(3B+2)Z^3 .
\end{aligned}\tag{2}
$$

Here is a derivation following the regeneration and excursion arguments in [1,2]. Each attempt consists of an exponential wait at a gate and an excursion to the next gate visited, possibly the starting one. In the Laplace variable $s$, put $D_s=(K+sM)^{-1}$ and $J=c_0(1+r)+\mathbf1^\top(c_L+r c_R)$. The forward, backward and returning transforms including their probabilities are respectively
$$
 \frac{c_0+c_L^\top D_s c_R}{J+sm},\quad
 r\frac{c_0+c_L^\top D_s c_R}{J+sm},\quad
 \frac{c_L^\top D_s c_L+r c_R^\top D_s c_R}{J+sm}.
$$
These follow by the killed interior equations and symmetry of $D_s$. Summing the geometric series of returns gives a waiting time to either neighbor independent of direction. It is the sum of independent $S,D$, the successful excursion duration alone and the remaining duration including all gate waits. Their transforms satisfy
$$
 \mathbb E e^{-sS}=\frac{c_0+c_L^\top D_s c_R}{C}
    =1-as+bs^2-ts^3+O(s^4),
\quad
 (\mathbb E e^{-sD})^{-1}=
 \frac{J+sm-c_L^\top D_s c_L-r c_R^\top D_s c_R}{hC}
 =1+(Us-Vs^2+Ws^3)/h+O(s^4).
$$
Indeed the final holding time at the gate is independent of the successful excursion. The expansions use self-adjointness of $G$ in the mass inner product. For the number of such exits to hit the gate one step ahead, the generating function $P$ satisfies $hP(z)=z(1+rP(z)^2)$. Differentiating $\log P(e^s)$ gives the first three cumulants $c,cB,cB(3B+2)$ with $c=h/(1-r)$. All moments exist by finite-state transience for a single exit and analyticity of this root at one. Composing the cumulants gives $\kappa_3(T)=c F/h^3$.

If $a=0$ then $S=0$ almost surely and $F>0$ since $m>0$. Otherwise
$$
  \kappa_3(S)\ge-a^3/4
$$
by $z^3-3z^2+2z\ge-z/4$ for $z=S/a\ge0$ and $\mathbb E z=1$. Apart from $h^3\kappa_3(S)$ all terms of (2) increase weakly with $r$, since $2b-a^2\ge0$ and $U,V,W$ are nonnegative affine functions with nonnegative slopes. The term $2BZ^3$ contributes derivative at least $8h^3a^3$, as $B'\ge4$. Thus
$$
                           F'(r)\ge 7a^3 .                         \tag{3}
$$
This concerns the specified conductance parametrization. No monotonicity assumption about how rates change in an experiment is used.

Scale all masses and conductances by the same factor to make $C=1$. Then multiply all masses by a common factor to have $a=1$, which only changes the time unit. If $F\le0$ then
$$
 \tfrac12\le b\le1,\quad 0\le t\le1,\quad 0\le U,V,W\le1,
 \qquad r<1/2.                                                    \tag{4}
$$
Indeed $6t\le6b-2$ and $4b^2\le6t$ by Cauchy on moments of $S$. Also $2U^3,6h^2W\le h^3/4$, and $V^2\le UW$ by Cauchy. The last term in (2) forces $B(3B+2)\le1/4$. For $r\ge2^{-26}$ the total interior mass is at most $2^{29}$ by $p^2+q^2\ge1/2$ and (1), and $m\le1$.

## 3. Uniform reduction lemma

Fix $2^{-26}\le r\le1/2$ and a cell normalized as above with $F\le0$. For every $R=2^{j+150}$ there is an array of the size and precision in Section 1 (regardless of whether $r$ is on the mesh) with
$$
                  F_{\rm array}(r)\le F(r)+2^{40}/R .             \tag{5}
$$
We give all details since arbitrarily slow traps, arbitrarily fast edges and small site masses all matter. Use $\delta=1/R$. Matrix inequalities on entries are stated explicitly. Vector sup norms and their induced matrix norms are used unless a mass norm is indicated.

### 3.1 Slow and fast rates

At each interior site $i$, add conductances $\delta M_i p_i,\delta M_i q_i$ to the respective terminals, where $M_i$ is its mass. The harmonic functions stay fixed and the capacity becomes $1+\delta$ by (1). Divide all conductances by $1+\delta$ to restore $C=1$. Masses stay unchanged. The new Green operator is
$$
      G_1=(1+\delta)D,\qquad D=(K+\delta M)^{-1}M.
$$
Here $0\le D\le G$ entrywise by $G-D=\delta GD$ and positivity, and $D\mathbf1\le\mathbf1/\delta$ by the minimum principle. In particular $b_1$ lies between $b-\delta t$ and $(1+\delta)b$, since $\langle p,GDq\rangle\le \langle Gp,Gq\rangle$. Further,
$$
 V_1\le(1+\delta)V,\qquad t_1\le(1+\delta)^2 t,\qquad W_1\le(1+\delta)^2 W.
$$
No lower bound on $t_1$ or $W_1$ is needed.

Now attach one leaf to every interior site with edge conductance $M_i/\delta$, move the mass to the leaf and eliminate the old interior nodes electrically, retaining both terminals. This is an algebraic operation, with no zero-mass vertex in the resulting cell. The Schur complement has nonpositive off-diagonal entries by inverse positivity, zero row sums and connected support by the energy kernel. Terminals retain their masses. For an injection $M f$ on the leaves and grounded terminals, the old sites have potentials $G_1 f$ and the leaves an additional $\delta f$. At zero injection harmonic values and capacity do not change. Thus
$$
 G_2=G_1+\delta I,\qquad
 \|G_2\|_\infty\le3R,\qquad \|G_2^{-1}\|_\infty\le2R .
$$
The last estimate holds because elimination only decreases the leaf diagonal, originally $M_i/\delta$, and interior row dominance bounds the absolute row sum by twice the diagonal after dividing by mass. Consequently the total conductance of all edges incident to interior sites is at most $2^{29}R$, and the direct edge is at most one.

We still have $C=a=1$, and $U$ is unchanged. We have $b_2=b_1+\delta$, $t_2=t_1+2\delta b_1+\delta^2$, $V_2\le V_1+\delta U$, $W_2\le W_1+2\delta V_1+\delta^2 U$. Hence $|b_2-b|\le 2\delta$ and each of $t,V,W$ has increased by at most $8\delta$. They may have decreased by much more.

### 3.2 Aggregating arbitrarily many sites

In this paragraph the input is the leaf network. Write $H=G_2^{-1}$ and use $p,q,x,y$ for its coordinates. Partition sites by the three values $p,x,y$ on bins of width $\eta=R^{-12}$, using integer parts after division by $\eta$. There are at most $R^{42}$ occupied boxes since these coordinates are bounded by $3R$. Identify sites in each box, sum masses and conductances between boxes and to the terminals, and drop loops. The graph stays connected. Denote mass averaging within boxes by $J_0$ and repetition from boxes to sites by $P_0$. The new interior operator is
$$
                 \bar H=J_0 H P_0 .
$$
This follows by summing the conductance equations, with the same averaging for terminal rates. Bars denote exact new solutions. Each coordinate $f=p,q,x,y$ satisfies $\|P_0J_0 f-f\|_\infty\le\eta$, so
$$
        \|\bar H J_0 f-J_0 H f\|_\infty\le2R\eta .
$$
Since $H(x+y)=\mathbf1$, we have $\bar H J_0(x+y)\ge(1-4R\eta)\mathbf1$. Inverse positivity gives $\|\bar H^{-1}\|_\infty\le6R$. Applied to the harmonic equations this yields
$$
 \|\bar p-J_0p\|_\infty,\ \|\bar q-J_0q\|_\infty\le12R^2\eta .
$$
For the equations with right sides $p,q$ this gives
$$
 \|\bar x-J_0x\|_\infty,\ \|\bar y-J_0y\|_\infty
 \le6R(2R\eta+12R^2\eta)\le84R^3\eta .
$$
Thus all four repeated coordinates differ by at most $R^{-8}$. The change in $C$ is at most $2^{29}R\,R^{-8}$ by the terminal formula. Each numerator in (1) changes by at most $2^{29}\cdot24R\,R^{-8}$, by comparing the products before summation, since all coordinates are bounded by $6R$. Both estimates are below $R^{-6}$. Hence each of the six coefficients changes by at most $R^{-5}$, using $C=1$ before aggregation and the coefficient bounds in 3.1.

### 3.3 A rational mesh even for rare sites

Suppress bars for the aggregate cell. Let $N\le R^{42}$ be the number of interior vertices and $\tau=R^{-120}$. Round masses (including $m$) and conductances up to the nearest multiple of $\tau$. Keep zero conductances zero at this step. Then add $R^{44}\tau$ at every interior site to its conductance to the left terminal. Set the other terminal's mass from $r$ as usual. Primes denote the rounded network. All entries subject to the mesh lie below $R^3$ by the total bounds above. The total absolute change of the meshed data is below $R^{-32}$, since it is bounded by $(N+2)^2\tau+NR^{44}\tau$.

We need a stability estimate independent of the smallest mass. Put $z=G\mathbf1=x+y\le6R$. Then
$$
                       K'(z+\mathbf1)\ \ge\ M'\mathbf1 .
$$
Indeed $Kz=M\mathbf1$, $K\mathbf1\ge0$, and rounding interior edges can lose at most $6RN\tau$ in each row. The extra grounding adds at least $R^{44}\tau$ which also covers rounding the mass. Thus $G'\mathbf1\le7R$. By symmetry and nonnegativity,
$$
 \|(K')^{-1}e\|_{1,M'}\le7R\sum_i |e_i|,\qquad
 \|f\|_{1,M'}=\sum_i M_i' |f_i|.                                   \tag{6}
$$
In fact $(M'\mathbf1)^\top(K')^{-1}=(G'\mathbf1)^\top$.

For harmonic $p,q$, inserting the old solution in the new equation gives a residual of ordinary one-norm at most $2R^{-32}$, because a changed edge has voltage difference at most one and contributes to at most two rows. Thus both harmonic errors in (6) are below $R^{-30}$. For $x,y$ the changes in the right sides have one-norm at most $R^{-30}+R^{-32}$ each, including mass rounding. The matrix change on an old potential contributes at most $12R\,R^{-32}$. By (6) the two potential errors are below $R^{-28}$ in the new mass norm. No division by the smallest individual mass occurs.

By the minimum Dirichlet energy with boundary values one and zero, $0\le C'-C\le R^{-32}$ (test the old harmonic function). Each product in a numerator changes by at most $14R\,R^{-28}+36R^2 R^{-32}$ after summation, using the bounds $6R,7R$ and the new mass norm. Each coefficient thus changes by less than $R^{-24}$ including the gate term and capacity division, since $C>1/2$ and the old coefficients are at most three.

To finish (5), each of $a,b,U$ differs from the original by at most $10/R$, and each of $t,V,W$ exceeds its old value by at most $10/R$. In (2) the last three coordinates $t,V,W$ enter with nonnegative coefficients at fixed $a,b,U$. On the box of six nonnegative coordinates bounded by three, every first partial derivative in absolute value is below $2^{24}$ by (2), using $h\le2,B\le8,Z\le9$. Raise $t,V,W$ if needed to their original values plus $10/R$ and apply the derivative bound. This proves (5).

## 4. An explicit starting example

We use the path with a shortcut from [1,2], with a different discretization and masses. The integer recurrences in the function witness in check.py specify the entire example. There are 1200 interior sites in path order. In the notation of that function, $r=r_0$, $m=1$, $M_i$ is the integer list m, $p_i=(\mathrm{zz}[i]/10^{18}-r)/(1-r)$ and $q_i=1-p_i$. Extend $q$ by zero and one at the two ends. The path conductances are $\lambda/(q_{i+1}-q_i)$ with $\lambda=83382/100000$, and the shortcut has conductance $1-\lambda$. Thus $C=1$, and $p,q$ are harmonic by constant path current. Use terminal masses $1,1/r$ and divide conductances by the corresponding source mass for all rates.

For the interior inverse the entry $(i,j)$ is $q_{\min(i,j)}p_{\max(i,j)}/\lambda$ since its flux has unit jump. The script also checks $Kx=Mp$, $Ky=Mq$ row by row with exact fractions. It gives
$$
 \left\lfloor 10^{12} F(r_0)/(h a)^3\right\rfloor=-2767978,\qquad
 r_0\sum_{i=0}^{74}\frac{(17048/1000)^i}{i!}>1.
$$
In particular $F(r_0)<0$ and $-\log r_0<17.048$. This calculation supplies its own starting bound. The previous general lower bound 14.75 in [2] is independent of the reduction.

## 5. Proof of the series

Write $r_*$ for the supremum of feasible inverse biases, where feasibility means strict negativity. By (3), feasibility extends downwards, and by continuity it is open in $(0,1)$. By (4) and Section 4, $r_0<r_*\le1/2$ and $A_*=-\log r_*$. A zero above $r_*$ would by (3) give negative values there as well. Hence below $A_*$ every third moment is strictly positive.

All arrays represent genuine cells. The lists give nondecreasing maxima, since older meshes divide into newer ones, all size and entry caps increase and the bias grids are nested. In particular $r_j\le r_*$. Take any feasible $r$ arbitrarily close to $r_*$ from below, with $r>r_0$. Normalize its witness as in Section 2. Put $r'=s_j(\lfloor r/s_j\rfloor-1)$. Then $s_j\le r-r'<2s_j$ and $r'\ge2^{-26}$ by the explicit $r_0$. Keeping conductances, interior masses and first terminal mass fixed, (3) gives $F(r')<-7s_j$. The normalization is unchanged. Apply (5) **at** $r'$. Since $2^{40}/R<7s_j$, a negative array at $r'$ occurs in the finite test. Therefore $r_j\ge r_*-2s_j$. This implies
$$
  0\le\log(r_*/r_j)\le 2s_j/2^{-26}=2^{-j-2}.
$$
The result follows by telescoping. In particular the certification of the omitted tail does not require finding the maximizing topology, detecting equality numerically, or guessing a cutoff for graph size.

## Sources and scope

1. X. Zhang and Z. Cui, [proposal 2638](https://github.com/OpenRSI-Foundation/physics-commons/issues/2638), [exit and path calculations](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/fcdf1e6484987485f33c4aacddad7c047db7c41b/earlytail). We use the setting, regeneration calculation and path with shortcut.
2. X. Zhang and Z. Cui, [solution 2678](https://github.com/OpenRSI-Foundation/physics-commons/issues/2678), [pinned material](https://github.com/DelicateNorman/pc-90270/tree/f9cc61eb7489bdacdd54175da329bf562d6102a8). Their excursion decomposition and the split between successful and returning contributions underpin (1)–(2). Their 448-edge example and mass profile motivated the search in Section 4. Their published interval is $14.75\le A_*<17.05$. The argument above needs neither their lower certificate nor an assumption of optimality for any example.
3. A. Faggionato and V. Silvestri, [Random walks on quasi one dimensional lattices](https://arxiv.org/abs/1401.2256), regenerative background.
4. T. Wampler and A. C. Barato, [Skewness and Kurtosis in Stochastic Thermodynamics](https://arxiv.org/abs/2110.14540), first-passage background. Our threshold here is for the reversible cut cell in [1].

