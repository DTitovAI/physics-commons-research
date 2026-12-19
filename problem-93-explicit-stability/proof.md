# An explicit exclusion test for the three-helper controlled-sign gate

Denis Titov · Independent researcher

This is a partial result for OpenPhysics-Bench Problem 93. The estimates below require only contraction of the compressed matrix. In particular they allow any number of additional vacuum modes. All distances between matrices use the Frobenius norm.

## 1. Map, frame and statement

Order the ports as $(A1,B1,D_1,D_2,A0,B0,S)$ and number them from zero. $D_1,D_2,S$ are occupied auxiliary inputs and counted outputs. A choice of which input and which output to call $S$ can be made independently. Write $f(C)$ for the vector of 40 two-helper amplitudes on the first six ports. Each input uses a data pair from
$(4,5),(0,5),(1,4),(0,1)$ and the additional columns 2 and 3. For each input take all sorted output data pairs from $0,1,4,5$ and append rows 2 and 3. Use the permanent divided by $\sqrt2$ for a repeated output and the permanent itself otherwise. Write $g(L)$ for the same rule with one extra column and row 6. The target $T$ has a single nonzero entry per input, on the same pair, with signs $+,+,+,-$. Thus $\|T\|_2=2$.

Set $p=\sqrt6/9$, $s=\sqrt2$, $a=\sqrt{6-2\sqrt6}/6$, $b=\sqrt{6+2\sqrt6}/6$. Use

$$
U=\begin{pmatrix}
-1/3&s/3&-2/3&-s/3\\
-s/3&-1/3&s/3&-2/3\\
sb&sa&a&-b\\
sa&-sb&-b&-a
\end{pmatrix}\oplus I_2,\qquad
P=R\oplus I_4,\quad R=\begin{pmatrix}\cos t&i\sin t\\i\sin t&\cos t\end{pmatrix}.
$$

For each real $t$ let $N_t=PUP^*$. Define $\mathcal K_6$ by multiplying $N_t$ on the left and right by diagonal phases with arguments $\rho_j,\gamma_j$. Require
$\rho_4+\gamma_4=\rho_0+\gamma_0$, $\rho_5+\gamma_5=\rho_1+\gamma_1$ and $\sum_{j=0}^3(\rho_j+\gamma_j)=0$, all modulo $2\pi$. Define $\mathcal K_7$ using $N_t\oplus1$ and adding $\rho_6+\gamma_6$ to the last sum. These compact families attain amplitude $p$ by Section 2. Each phase action fixes the four target entries and multiplies every error entry by a unit scalar.

Let $L$ be any complex seven-dimensional contraction. Make the trial amplitude $\alpha$ real nonnegative by a counted row phase and put $r=\|g(L)-\alpha T\|_2$. Now make $L_{66}=d\ge0$ by a phase on row 6 compensated on row 2. When it vanishes one can keep the phase unchanged. This second operation preserves the full amplitude vector. Form

$$
L=\begin{pmatrix} A&z\\ w&d\end{pmatrix},\qquad h=1-d,\qquad
V=\frac{zw}{2-d},\qquad B=A+V,\qquad e=\operatorname{dist}(B,\mathcal K_6).
$$

Here $w$ is a row. The construction of $B$ is an algebraic test on a fixed matrix.

**Theorem.** For any such choice of ports and phases, if $e\le 1/50$ then

$$
\boxed{\quad \alpha\ \le\ p-\frac{11}{100}h-\frac{de}{1400}+\frac{17}{10}r.\quad} \tag{1}
$$

The test allows $0\le d\le1$. Exhibiting a single member of $\mathcal K_6$ within the stated distance suffices to exclude a strict improvement when $r=0$. The loss term in (1) uses the true minimum distance. At equality $\alpha=p$ for $r=0$, necessarily $d=1$ and $e=0$, so the singled-out ports separate by contractivity.

**Ordinary neighborhood.** Write $\delta=\operatorname{dist}(L,\mathcal K_7)$ after making $\alpha$ nonnegative. For $\delta\le1/100$,

$$
\boxed{\quad \alpha\ \le\ p-\frac{p}{8}\delta^2+\frac{17}{10}r.\quad} \tag{2}
$$

For exact maps these estimates bound success probability by squaring. Neither hypothesis is established for every candidate above $2/27$. The proof of (1) is computer-assisted, with a small integer certificate verifier.

## 2. A uniform differential estimate

Fix a nearest member $N$ of $\mathcal K_6$ to $B$. Undo its diagonal phases on both matrices. Transform by $P^*$ on the left and $P$ on the right, obtaining $U$ and $U(I+E)$. Then $\|E\|_F=e$. The transformed amplitude map keeps the physical input labels, first transforming their active photons by $R^*$, and reports output amplitudes in the rotated data basis. The inverse phase operations followed by this output change preserve the Euclidean norm. Write $T_t$ for the resulting target. We use the same linear change on all amplitude vectors in the proof.

In this frame the map at $U(I+E)$ has homogeneous expansion

$$
pT_t+JE+Q(E,E)+C_3(E)+C_4(E).
$$

The first term and the following identities have exact checks in Section 5. Here are explicit rules specifying every matrix in those checks. Let $c=\cos t$, $o=\sin t$, $x=\cos(2t)$ and $y=\sin(2t)$. Use the eight unnormalized input pairs
$(4,5),(0,5),(1,5),(0,4),(1,4),(0,1),(0,0),(1,1)$.
After appending the detector columns, combine the eight output lists into four by the block rows $1$, row 0 of $R^*$, row 1 of $R^*$, and $(x,-iy/2,-iy/2)$ on successive disjoint groups. In the target the last row instead has entries $-x,iy/s,iy/s$ on normalized output pairs $(0,1),(0,0),(1,1)$. The other three target rows have just the corresponding transformed input coefficients on their data pairs. To form $J$, replace one column $v$ of $U$ by column $u$ with coefficient $E_{uv}$, summing over positions and $u$. For $Q$ replace two different positions and symmetrize the ordered tensor indices by averaging. The rule counts positions even for identical columns. Let $Q_{\rm flat}$ act on the full ordered tensor square.

Define a complex-linear row $F$ (no extra conjugation) by the following entries and zeros elsewhere. Put $A_0=5x^2/12+y^2/4$ and

$$
W=\begin{pmatrix}
1/4+isxy/24 & sx^2/24-ixy/6\\
-sx^2/24-ixy/6 &1/4-isxy/24
\end{pmatrix}.
$$

* Input 0 has $A_0$ on pair $(4,5)$.
* Inputs 1 and 2 have the respective rows of $RW$ on the two active outputs paired with port 5 and port 4, respectively.
* Input 3 has $-x/12,-x/24-iy/(4s),x/24-iy/(4s)$ on $(0,1),(0,0),(1,1)$.

The identities are $FT_t=1$ and $FJE=p\,\mathrm{tr}(GE)$, where

$$
G^\mathsf{T}=
\begin{pmatrix}\ell I_2&D_0\\ D_0^*& I_2\end{pmatrix}
\oplus (A_0+1/4) I_2,\qquad \ell=x^2/3+y^2/2,
$$

$$
D_0=\begin{pmatrix}m&n\\-n&m\end{pmatrix}
+\frac{i x y}{4}\begin{pmatrix}s&-1\\-1&-s\end{pmatrix},\quad
m=-x^2/12,\qquad n=-s(x^2/3+y^2/4).
$$

Indeed $D_0D_0^*=(m^2+n^2+3x^2y^2/16)I_2$, and subtracting this scalar from $\ell$ gives $(54-63x^2+24x^4)/144\ge15/144$. The Schur complement gives $G>0$. The two identical two-dimensional spectral blocks each have trace $1+\ell\le3/2$, so $\|G\|_{\rm op}\le 3/2$.

For six phase directions take $(\rho,\gamma)$ on the first four ports equal to consecutive standard basis vectors 0 through 5 minus vector 6 in eight coordinates. Extend the row arguments by $\rho_0+\gamma_0,\rho_1+\gamma_1$ and the column arguments by two zeros. Use

$$
P_j=i(U^*P^*\operatorname{diag}(\rho)PU+P^*\operatorname{diag}(\gamma)P).
$$

Take $P_6=i(U^*S_0U-S_0)$ where $S_0$ exchanges active coordinates with zero action on all other ports. These are actual phase and angle derivatives in the $E$ coordinates. Stationarity of squared distance along each curve gives $\operatorname{Re}\langle P_j,E\rangle_F=0$ at the chosen nearest point. No uniqueness of that point or completeness of this tangent list is required.

The finite certificate establishes, uniformly in $t$,

$$
\|F\|\le0.57,\quad \|J\|_F\le3.4,\quad
\|Q_{\rm flat}\|_{\rm op}\le2.4,\quad |FQ(E,E)|\le0.45\|E\|_F^2,
$$

$$
\|E\|_F^2\le 22^2\operatorname{tr}(GHGH)+
9^2\|JE\|_2^2+16\sum_{j=0}^6(\operatorname{Re}\langle P_j,E\rangle_F)^2,
\quad H=-(E+E^*)/2. \tag{3}
$$

For a contraction $B$, $2H\ge E^*E$. Hence $\sigma=\operatorname{tr}(GH)\ge0$ and $\operatorname{tr}(GHGH)\le\sigma^2$ by the nonnegative spectrum of $G^{1/2}HG^{1/2}$. Consequently

$$
e\le\sqrt{22^2\sigma^2+9^2\|JE\|_2^2},\qquad \operatorname{Re} FJE=-p\sigma.\tag{4}
$$

## 3. Nonlinear and spectator errors

For input vector $u$ on six ports, use last input $\xi=wu/(2-d)$ in $L$. Its last output is $2\xi$, and the others are $Bu$. Contractivity gives

$$
I-B^*B\ge 3w^*w/(2-d)^2,\qquad I-BB^*\ge 3zz^*/(2-d)^2
$$

by also applying the argument to $L^*$. Both defects have operator norm at most $2e$ by comparison with the unitary $N$. In particular $B$ is contractive as required above. The final row and column of $L$ also have norm at most one. Thus $v=\|V\|_F$ satisfies

$$
v\le 2e(1+h)/3,\qquad v\le h(2-h)/(1+h),\qquad
v^2\le 2eh(2-h)/3. \tag{5}
$$

Expand the permanent by distinguishing whether the last column goes to the last row. Otherwise one original column goes to that row and is replaced in the other rows by $z$ times the corresponding entry of $w$. This counts repeated output rows with their correct multiplicities. It gives the exact formula

$$
g(L)=d f(A)+(2-d)Df_A[V]=d f(B)+\eta,\qquad
\eta=2hDf_A[V]-d\{f(B)-f(A)-Df_A[V]\}.
$$

We bound the degree-four map in physical input coordinates, preserving the output frame of Section 2 for $F$. In a single input each term with four specified column vectors has projected Fock norm at most $\sqrt{24}$ times the product of their norms. Indeed the full boson vector is $\sqrt{4!}$ times the orthogonal symmetrization of the tensor product, and the counted pattern is a projection. The four physical input columns are distinct. For perturbation norm $u$ the sum of their squared column changes is at most $u^2$. Their elementary symmetric sum of order $k$ is bounded by $\binom4k(u/2)^k$ by the elementary symmetric mean inequality and RMS. Combining four input norms costs at most a factor two.

At $B$, the terms of degrees 3 and 4 therefore have norms bounded by $\sqrt{24}e^3$ and $\sqrt{24}e^4/8$. For $e\le1/50$ and $R_B=f(B)-pT_t-JE$ in the transformed frame,

$$
\|R_B\|\le2.5e^2,\qquad |FR_B|\le0.51e^2.
$$

Let $Q_C$ denote the quadratic Taylor coefficient at a contraction $C$ in physical coordinates. For a perturbation $D'$ of norm $u$, each pair of changed columns leaves two columns untouched. Telescope the product of these last two columns between $N$ and $C$, at cost at most $2\|C-N\|_F$ in the product bound. The sum of pair products is at most $3u^2/2$. Including the four input norms gives

$$
\|(Q_C-Q_N)(D',D')\|\le6\sqrt{24}\|C-N\|_F u^2.
$$

On both segments from $N$ to $A$ and from $A$ to $B$, every point is a contraction and $\|C-N\|_F\le e+v\le7/150$. It follows that the bounds for $Q_C$ and $FQ_C$ on unit diagonal inputs are $3.78$ and $1.24$. They hold on pairs of unit inputs by the plus/minus polarization identity and parallelogram law. At $N$ the bound on $|FDf_N[V]|$ is $(3p/2)v$ by (4)'s underlying trace identity, since the perturbation in $E$ coordinates has rank at most one and norm $v$. Integrating the second derivative $2Q_C$ on the first segment gives

$$
\|Df_A[V]\|\le3.76v,\qquad |FDf_A[V]|\le0.53v.
$$

Use the integral Taylor remainder on the second segment. In either norm take the corresponding derivative and quadratic constants $(j,b')=(3.76,3.78)$ or $(0.53,1.24)$. From (5) the error is bounded by

$$
2hjv+db'v^2\le eh\left(\frac{4j(1+h)}3+\frac{2b'(1-h)(2-h)}3\right).
$$

The parentheses are convex in $h$, so both endpoints suffice. This proves $\|\eta\|\le11eh$ and $|F\eta|\le2.5eh$, including $d=0$.

## 4. Closing the estimate

Let $q=\alpha-dp$, $a_1=0.51de^2+2.5eh+0.57r$ and $a_2=2.5de^2+11eh+r\le5a_1$. From the real part of $F$ applied to the residual, and from the full residual using $\|T_t\|=2$,

$$
dp\sigma+q\le a_1,\qquad \|dJE\|\le a_2+2|q|.
$$

By (4), without division by $d$,

$$
de\le \Phi(q)=\sqrt{(22/p)^2(a_1-q)^2+81(a_2+2|q|)^2}.
$$

The triangle inequality grouping the $de^2,eh,r$ terms gives $\Phi(0)\le47de^2+226eh+48r$. For $q\le0$ the additional term is bounded by $83(-q)$ because $(22/p)^2+18^2<83^2$. For $0\le q\le a_1$, convexity gives $\Phi(q)\le\Phi(0)-29q$. Indeed for $a_1>0$ the normalized endpoint difference is

$$
\frac{\Phi(0)-\Phi(a_1)}{a_1}
=\sqrt{(22/p)^2+81u^2}-9(u+2)>29
$$

at $u=a_2/a_1\in[0,5]$, since the right side before comparison decreases up to 5 and the inequality holds there. For $a_1=0$ only $q=0$ occurs in this branch. Thus with $k=83$ or $29$ respectively,

$$
\alpha\le p-\left(p-\frac{226e}{k}\right)h
-\frac{1-47e}{k}de+\frac{48}{k}r.\tag{6}
$$

At $e\le0.02$ this gives (1). At $e\le0.015$ the loss coefficients on $h,de$ are at least $0.15,0.0035$.

To prove (2), undo the phases of a nearest member of $\mathcal K_7$. Before rephasing the last entry, denote it by $d_0$. We have $d=|d_0|\ge0.99$ and $|1-d_0|^2=(1-d)^2+d|1-\exp(i\arg d_0)|^2$. Making the last entry positive changes a single row of the upper left block by norm at most $|1-d_0|/\sqrt d$ because that row has norm at most one. The original upper left block error and $|1-d_0|$ have sum of squares at most $\delta^2$. The product of off-block norms is at most $\delta^2/2$. Hence

$$
e\le \sqrt{1+1/d}\,\delta+\delta^2/2<0.015 .
$$

The compensation preserves the family and $\delta$. Compare the resulting $L$ to $N\oplus1$ and use (5) to get

$$
\delta^2\le(e+v)^2+2(1-d^2)+h^2
\le 2e^2+(4+8e/3)h.
$$

Now $0.15\ge(p/8)(4+8e/3)$ and $0.0035d\ge pe/4$, proving (2). All scalar roundings here and in Section 3 are checked with rationals in [slack.py](slack.py).

## 5. Verification of the uniform inequalities

The verification in [uniform.py](uniform.py) takes only the displayed constructions as inputs. This section gives its finite proof procedure.

**Exact samples.** Factor $\tau=\sqrt{6+2\sqrt6}$ from each detector row of $U$, using $6a=(\sqrt3-\sqrt2)\tau$. Every four-photon permanent has both rows, even after column replacements. In the phase derivatives the detector terms occur as row outer products and the angle derivative only uses active rows. Thus the real and imaginary parts needed lie in $\mathbb Q(\sqrt2,\sqrt3)$ for rational $c,o$. The script verifies unitarity and uses integer numerators in the basis $1,\sqrt2,\sqrt3,\sqrt6$. It checks the exact base amplitudes, $FT_t$ and every coefficient of $FJ$.

**Five positive matrices.** The first two tests are scalar squared margins for $F,J$. The third is the realification of $2.4^2 I-Q_{\rm flat}Q_{\rm flat}^*$. For the fourth, reshape $F Q_{\rm flat}$ into a complex symmetric $36$ by $36$ matrix $M$. Subtract the real symmetric matrix with block rows $(\Re M,-\Im M)$ and $(-\Im M,-\Re M)$ from $0.45 I$. The quadratic form subtracted is the real part of $FQ(E,E)$, and arbitrary scalar phases of $E$ give the modulus bound. The fifth matrix is the right side of (3) minus its left side in coordinates of real entries followed by imaginary entries, both in row order. In particular the trace term uses the realification of $G\otimes G^\mathsf{T}$ projected on both sides onto Hermitian matrices.

**Coverage.** It suffices to take $0\le t\le\pi/2$. Negating $t$ conjugates the amplitudes, with an immaterial additional minus sign on conjugated tangent vectors. Shifting $t$ by $\pi$ reverses both single-active input rows and their dual coefficients, preserving all tests. For $u=\tan(t/2)\in[0,1]$, $c=(1-u^2)/(1+u^2)$ and $o=2u/(1+u^2)$. The degrees in $c,o$ are at most 2 for the input combinations, $J,Q,T_t$ and tangents, 4 for $G$, and 5 for $F$. Multiplying each test matrix or identity difference by $(1+u^2)^{10}$ gives entrywise polynomials of degree at most 20. Thus 21 exact nodes $i/20$ prove all zero identities by interpolation. Positivity uses the following additional argument.

**Bernstein bounds.** For $n=20$, the weight from sample $i$ to Bernstein control $k$ is

$$
\frac{(-1)^{n-i}\binom ni}{n!\binom nk}
[z^k]\prod_{j\ne i}(-j+(n-j)z).
$$

This is the Lagrange polynomial in homogeneous Bernstein coordinates. At each node integer square roots on the $2^{256}$ grid bound all three radicals. The code asserts that every entry of the polynomial sample on the $2^{176}$ grid differs from its stored integer by less than two units. It propagates these errors with the absolute interpolation weights and rounds down on a $2^{64}$ grid. For a symmetric matrix of size $m$ an entry error bounded by $b$ costs at most $mb I$ in Loewner order by the row-sum bound. Each stored control is thereby a lower matrix bound. Midpoint de Casteljau subdivision averages two lower bounds and deducts $m$ more diagonal units to cover integer flooring.

**Positive pivots.** For each stored lower matrix the code eliminates a positive last pivot $d'$ with last column $v'$ above it. It subtracts the entrywise floor of $v'v'^\mathsf T/d'$ and the remaining size in diagonal units. This lower-bounds the exact Schur complement by the same row-sum argument. All pivots must be strictly positive. When a control fails the sufficient test, the code subdivides the full interval of controls. Positive controls certify the entire subinterval by the nonnegative Bernstein basis. The first four tests pass on $[0,1]$. The fifth passes on $[0,1/4],[1/4,3/8],[3/8,1/2],[1/2,1]$. This proves (3) and all four norm bounds between as well as at the samples.

## 6. Scope and examples

$N_t\oplus d$ is exact at amplitude $dp$ with $e=0$, even for $d=0$. A genuinely mixed unitary example starts with $N_t\oplus1$ and right multiplies by a real rotation on the occupied input slots 2 and 6 with cosine $d=1221/1229$ and sine $140/1229$. Exactly one photon in the last output selects one photon in each of the two rotated modes. Its amplitude factor is $2d^2-1$. The compressed $B$ differs from $N_t$ only by multiplying column 2 by $d-(1-d^2)/(2-d)$. Thus $e\le 3(1-d)/(2-d)=24/1237<1/50$, whereas $\delta\ge\sqrt{2(1-d^2)}>0.16$ from the two off-diagonal blocks for this fixed pairing. This example illustrates the wider test region. It gives a smaller probability than $2/27$.

The inequalities apply after any allowed independent permutations of occupied helper inputs and counted outputs. No argument places an arbitrary higher-scoring circuit in one of these regions. The remaining question is whether circuits outside all of them can beat $2/27$.
