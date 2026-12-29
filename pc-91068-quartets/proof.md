# Five groups of four tangent Michelsons and the last quarter-turn case

[PC-91068](https://openrsi.foundation/openrsi-physics/commons/p/PC-091068/) · Partial result

## 1. Result

Count instruments with multiplicity. Sign changes of the detector tensor are immaterial. A **group** here consists of four nonpolar instruments at one height, with the same arm roll modulo a quarter turn relative to the local meridian. Their four azimuths may be chosen independently, including repetitions.

**Theorem.** No exact timing array has two instruments at one pole, one at the other and five such groups. There is no distinct-height assumption.

**Corollary.** In the search for fewer than 24 instruments, no solution can have rotational symmetry of order at least four. This leaves the unrestricted bounds $19\le N_{\min}\le24$ unchanged. There is no exclusion here of asymmetric arrays in general, or of twofold and threefold rotations.

The original [proposal by Zhang and Cui, #9467](https://github.com/OpenRSI-Foundation/physics-commons/issues/9467) gives the condition and the 24-instrument construction. [My previous result, #11012](https://github.com/OpenRSI-Foundation/physics-commons/issues/11012) gives the unrestricted lower bound 19. The [short-orbit proof in #12620, Sections 3–4](https://github.com/yuema137/physics-commons-tasks/blob/85376409da7999dfeefde08bca85201a1a870b43/results/pc-091068-cyclic-orbits/array.txt) excludes order at least five for 19 through 23, and for order four leaves exactly the pole counts and five orbits covered here. A nonpolar quarter-turn orbit is a group in our sense. These results imply the corollary. The theorem uses an integer interval calculation. The program and the exclusion argument are given below.

## 2. Moments

Use $R=(a,b,n)$ right-handed with $n$ the site, $D=aa^\top-bb^\top$ and $E=[n]_\times D$. The empirical means of all components of
$$
 D\otimes D\otimes n^{\otimes j},\qquad 0\le j\le2,                \tag{1}
$$
agree with uniform rotation averages. For completeness, averaging $(D:H)^2$ over roll gives $\mathrm{tr}(H^2)-2n^\top H^2n+(n^\top Hn)^2/2$ for symmetric trace-free $H$. Use the uniform sphere averages of even monomials of degree $2r$ (sum over pairwise contractions divided by $(2r+1)!!$, from polarizing the moment in one direction). Multiplying by $(\tau+n\cdot v)^2$ gives precisely the target in PC-91068. Conversely for fixed $\tau,v$ the difference in any rotated diagonal trace-free subspace is a binary quadratic vanishing on the three lines where one eigenvalue is zero. Each such strain is transverse to some unit vector. Thus it vanishes identically, and diagonalization and polarization give (1). Since $D^2=I-nn^\top$ and $D:D=2$, site moments through degree four follow too.

In particular products of any two entries of $D,E,n\otimes D$, or their complex linear combinations, have their uniform averages. A product of nonzero total azimuthal order has zero average by axial rotation. This holds for bilinear products as well as for products involving conjugation, using the corresponding order sign.

Orient the axis toward the double pole. Label the group heights $t_i$ in increasing order, with ties allowed, $1\le i\le5$. The first four power sums are $(23\,{\bf1}_{j\ {\rm even}}/(j+1)-2-(-1)^j)/4$ for $1\le j\le4$. Newton's identities give precisely the final quintic in #12620. The heights are all the roots counted with multiplicity of $p(t)=y$ with one unknown level $y$, where
$$
 p(t)=92160 t^5+23040t^4-50880t^3-5520t^2+6719t.                   \tag{2}
$$
Its derivative changes sign once in each successive interval cut out by $-1,-1/2,0,1/3,1$, since all four changes occur and the degree is four. In particular there is no triple root.

At azimuth zero put $n=(\rho,0,t)$ and use the tangent basis $(t,0,-\rho),(0,1,0)$ with $\rho=\sqrt{1-t^2}$. Write $c=\cos\theta$, $s=\sin\theta$ for twice the roll angle, so the tangent matrix of $D$ is $((c,s),(s,-c))$. Put
$$
 h=(1-t^2)^2,\qquad u+iv=h e^{2i\theta}.
$$
The group values are well defined even if $D$ changes sign, since we can choose all four signs in a group consistently. The entries $D_{zz}=\rho^2 c$, $E_{zz}=-\rho^2 s$ vanish at both poles. Averaging $D_{zz}^2$ times $1,t,t^2$ and $D_{zz} E_{zz}$ times $1,t$ gives
$$
 \sum_i (h_i+u_i)(1,t_i,t_i^2)=(\sum_i h_i,0,46/105),
 \quad \sum_i v_i(1,t_i)=(0,0),\qquad u_i^2+v_i^2=h_i^2.         \tag{3}
$$
In fact $4\sum h_i=23\cdot8/15$ and the continuous mean of $t^2h$ is $8/105$.

## 3. Forcing the four azimuths

Use $+$ for contraction with $(1,i,0)$. With the azimuthal factor removed the following are columns of orders zero and one, respectively, up to nonzero group scalings:
$$
 A_i=(c,s,tc)^\top,\qquad
 B_i=\left((t+1)e^{i\theta},(t-1)e^{-i\theta},
 (3t-1)(t+1)e^{i\theta}+(3t+1)(t-1)e^{-i\theta}\right)^\top .
$$
Indeed the actual first column is $\rho^2 A_i$, from $D_{zz},-E_{zz},tD_{zz}$. The second is $\rho B_i$ times $e^{i\varphi}$ at azimuth $\varphi$. Its first two entries use $-D_{+z}\pm iE_{+z}$ in the appropriate order. Its third uses $-2(2tD_{+z}+n_+D_{zz})$. Both vanish at the poles. Write $A,B$ for the two three-by-five matrices.

Both have rank three. The respective Hermitian covariances are uniform by (1) and positive definite. Indeed the components within each displayed column are independent functions of $t,\theta$ by separating $c,s$ or $e^{\pm i\theta}$. The nonzero scalings and complex phases cannot change the column spans.

For all parameters surviving (2)–(3) the checker either certifies the following rank conditions or subdivides further, unless a contradiction has already been proved:
* At most two of the five cosines $c_i$ vanish. Thus any three columns of $A$ have rank at least two. Three proportional columns would require three zero cosines, or three equal heights.
* Every pair of columns of $B$ is independent and every four span dimension three.

Here is why these tests suffice. Define $s_{m,i}=\sum_{j=1}^4 e^{im\varphi_{ij}}$. Cross moments of the two orders and bilinear order-one moments give
$$
 A\,\mathrm{diag}(\rho_i^3 s_{1,i})B^\top=0,\qquad
 B\,\mathrm{diag}(\rho_i^2 s_{2,i})B^\top=0.                     \tag{4}
$$
If $k>0$ entries of the diagonal are nonzero, restrict to those columns. The two restricted ranks must sum to at most $k$, by containment of one image in the kernel of the other factor. In the first equation for $k=1,2,3,4,5$ the respective lower bounds on the sums are $2,3,4,5,6$. In the second they are at least as large. So both azimuthal sums vanish in each group. For four complex numbers of modulus one, vanishing first and second power sums give vanishing first and second elementary symmetric coefficients. The third is the product times the conjugate of the first. The fourth powers are therefore identical within the group, and we denote their common unit value by $\lambda_i$.

## 4. A test with the poles eliminated

At azimuth zero put
$$
 P=\tfrac14(1+t)^2e^{i\theta},\quad Q=\tfrac14(1-t)^2e^{-i\theta},
 \qquad R=(t-1)P+(t+1)Q .
$$
These are order-two components, acquiring the factor $e^{2i\varphi}$ at general azimuth. Indeed
$$
 D_{++}=2(P+Q),\qquad E_{++}=2i(P-Q),\qquad
 tD_{++}+2n_+D_{+z}=2[(3t-2)P+(3t+2)Q].
$$
The last bracket is $3R+P-Q$. The formulas extend to polar frames with arbitrary azimuth convention. At either pole $PQ=R=0$.

Consequently order-four averages of the four bilinear products below vanish, receiving no polar contributions. Thus
$$
 \sum_i\lambda_i L_i=0,\qquad
 L_i=16(PQ,PR,QR,R^2)_i^\top .                                  \tag{5}
$$
All five maximal minors of this four-by-five matrix must have the same modulus. At rank four the signed minors span the kernel, which contains the unit-modulus vector. At lower rank the minors are all zero, so the necessity is unconditional.

For $g=(1+t)/(1-t)$ the first three entries of $L$ are
$$
 h,\quad (t-1)g^2(u+iv)+(t+1)h,\quad
 (t+1)g^{-2}(u-iv)+(t-1)h .
$$
The last is $(t-1)L_2+(t+1)L_3$ with one-based numbering. This avoids extracting the half-angle.

## 5. Exhaustion certificate

Run `python3 -IB check.py` in this directory with assertions enabled. The program uses no packages or floating-point decisions. Its only floating-point display is on the failure exit. All bounds in successful runs use integers.

1. The interval endpoints are multiples of $2^{-49}$. Addition and sign changes are exact. Products take the minimum and maximum endpoint products rounded outward. Reciprocals on positive intervals are bounded in reverse order, negative intervals by negation. The square function includes zero across a sign change. The square root uses the integer floor and one extra unit at the upper end.
2. Bracket the four critical points in (2) to one mesh unit by exact derivative signs. The admissible $y$ interval is bounded below by the largest of the three branch minima and above by the smallest of the three maxima, taking outer enclosures. On each of the five monotone branches integer bisection encloses the inverse at the two level endpoints, exchanging their roles on decreasing branches. The bisection comparisons in the branch interior evaluate the exact scaled polynomial. At a critical bracket the adjacent mesh point is included as well, giving clamped enclosures even when the outer level bound exceeds the true extremal value. This handles double roots. All remaining heights are strictly inside $(-1,1)$ as checked.
3. The three box variables are $y,u_2/h_2,u_4/h_4$. The two cosine ranges start at $[-1,1]$. Conjugation permits $v_2\ge0$ and both signs of $v_4$ are covered. For $i,j,k$ a permutation of $1,3,5$, test the first equation of (3) against $(t-t_j)(t-t_k)$ to solve for $h_i+u_i$ after subtracting groups 2 and 4. The denominators between alternating roots stay away from zero. Intersect with $|u_i|\le h_i$. Try both signs of $v_3$ and solve the two linear sine equations for $v_1,v_5$. Reject if either fails its magnitude enclosure. This does not divide by any sine.
4. The function `ranks` tests possible zero cosines using $u=-h$ and $v=0$. Multiply each $B$ column by $h e^{i\theta}$, so the first entries become $(t+1)(u+iv)$ and $(t-1)h$. Distinct heights give pair independence by the strictly monotone ratio of absolute values. Otherwise test the two-by-two determinant directly. For each four-column subset require at least one three-by-three determinant excluding zero. The set called `need` tracks the omitted indices still requiring a witness.
5. Only after those rank tests succeed does `minors` intersect the squared-modulus enclosures of (5), using Laplace expansion in the first two rows. Empty intersection excludes the entire branch. Any uncertainty leads to bisection of the original box. Both halves retain the midpoint. A depth cap causes explicit failure if a branch remains unresolved.

With the supplied order of bisection there are 230501 terminal boxes over the two initial signs. Maximum depth is 40. Every box is excluded. This proves the theorem.
