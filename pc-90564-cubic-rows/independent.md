# A sharp stabilizer-purity bound with independently chosen cubic phases

**Partial solution to [PC-90564](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90564).** For two five-level systems use the product Pauli convention of the question, including the identity. Write $E$ for the uniform mean over one index in $\mathbb F_5$, and $\omega=e^{2\pi i/5}$. Consider
$$
 c_{xz}=\frac{\sqrt{p_x}}5 e^{i\theta_x}\omega^{f_x(z)},\qquad
 f_x(z)=C_xz^3+A_xz^2+B_xz,\qquad p_x\ge0,\quad E p=1 .
$$
All fifteen coefficients are arbitrary elements of the field. All five real phases and all five normalized row weights are free, including zero weights. Then

1. $P(c)\ge49/625$, and this minimum is attained in the family.
2. If $C$ is nonconstant then $625P(c)>49+1/20$. For **any** normalized complex $c'$ with $\sqrt{1-|\langle c,c'\rangle|^2}\le1/8000$, this implies $625P(c')>49$.
3. Equality in the family requires constant $C$ and $p_x=1$ for every $x$. These are necessary conditions. The claim does not classify all minimizers.

The [common-coefficient calculation](proof.md) handles constant $C$, including attainment by the field trace cubic. For nonconstant $C$ the proof uses a [finite verifier](cubic.cpp) with [recorded counts](cubic-checks.txt). The family fixes the magnitudes within each row and constrains the within-row phases. The full optimization over 25 complex amplitudes remains open here.

## Retaining the variance of the conditional powers

For shift $(s,t)$ and frequency $(u,b)$ let
$$ W_{st}(u,b)=\sum_{x,z}\overline{c_{x+s,z+t}}c_{xz}\omega^{ux+bz},
 \qquad 625P=25\sum_{s,t,u,b}|W_{st}(u,b)|^4 .$$
Put $w_s(x)=p_xp_{x+s}$, $m_s=E w_s$, $v=E(p-1)^2$. With
$$ Z_x^s(t,b)=E_z \omega^{f_x(z)-f_{x+s}(z+t)+bz},\qquad
 R_x^s(t,b)=|Z_x^s(t,b)|^2-1/5,$$
Parseval in $x$ gives $H_b=\sum_u|W_{st}(u,b)|^2=E_x w_s(x)|Z_x^s(t,b)|^2$ and $\sum_b H_b=m_s$. Thus
$$25\sum_{u,b}|W_{st}(u,b)|^4\ \ge\ 5\sum_b H_b^2
=m_s^2+\frac15\sum_b\left(\sum_x w_s(x)R_x^s(t,b)\right)^2.$$
Let $G_s(i,j)=\sum_{t,b}R_i^s(t,b)R_j^s(t,b)$, omitting $t=0$ when $s=0$. Reversing a displacement preserves the squared powers after relabelling the rows and negating $t,b$. Hence the sum of the five weighted Gram forms is
$$F=w_0^T G_0 w_0+2 w_1^T G_1 w_1+2w_2^T G_2 w_2.$$
For $\widehat p(u)=E_x p_x\omega^{ux}$ set $T=\sum_{u\ne0}|\widehat p(u)|^4$. Parseval gives $\sum_s m_s^2=5(1+T)$ and $T\ge v^2/4$. The shift $(0,0)$ contributes exactly $25(1+T)$ in place of its baseline $m_0^2=(1+v)^2$. Thus
$$625P\ \ge\ 50(1+T)-(1+v)^2+F/5,\qquad
 5(625P-49)\ \ge\ F+\tfrac{115}2 v^2-10v.$$
Homogenize by taking $\mu=E p$, $v=E p^2-\mu^2$. It suffices to prove for each pattern, on the nonnegative orthant excluding the origin,
$$Q(p)= F+\tfrac{115}2 v^2-10v\mu^2-\tfrac14\mu^4>0. \tag{1}$$
This handles all continuous weights without sampling them.

## Phase reduction

Invertible affine coordinate changes preserve $P$ by relabelling translations and frequencies. Adding any quadratic polynomial to the phase exponent shifts each frequency by a displacement-dependent vector and also preserves $P$.

* Permute $x$ affinely and dilate $z$ to set $C_0=1$. A nonconstant vector has a nonzero entry and cubing permutes the nonzero field elements. Take the least such vector in lexicographic order. Function keepC divides by every possible nonzero initial entry after affine permutation. There are 52 representatives of the 3,120 nonconstant vectors.
* A shear and translation $z\mapsto z+\lambda x+\nu$ changes $A_x$ by $3C_x(\lambda x+\nu)$. Adding a multiple of $z^2$ permits $A_0=0$. After normalization the changes are $s(C_x-1)+b x C_x$. These operations can change $B$ and the free row phases. Function keepA selects one vector in each such orbit. The span of $1,C,xC$ has size 125 for 51 representatives and size 25 for the other one. This gives $51\cdot25+125=1400$ pairs.
* Adding multiples of $z$ and $xz$ sets $B_0=B_1=0$. Check the other $5^3$ possibilities. This gives $175000$ quartics. Further equivalences are harmless.

Only the purity needs to be invariant for this reduction. We establish the strict bound on representatives, then transfer it to the original states.

## Certificate arithmetic

At fixed $x,s,t,b$ take the five residues in the exponent of $Z$. Let $n_d$ count their ten unordered pairs at cyclic distance $d=0,1,2$. Expanding the squared absolute value and pairing conjugates gives
$$50R=4n_0-n_1-n_2+(n_1-n_2)\sqrt5.$$
Consequently $2500G_s(i,j)$ is an integer pair $a+b\sqrt5$. Function lo bounds its value scaled by $10^6$ from below using $2236067<10^6\sqrt5<2236068$, with the upper endpoint for negative $b$.

To expand $2500Q$, index ordered monomials by $(i,j,k,l)$. Put $A=5{\bf1}_{i=j}-1$ and $B=5{\bf1}_{k=l}-1$ locally. Since $v=\sum_{i,j}A p_i p_j/25$ and $\mu^2=\sum_{i,j}p_ip_j/25$, the last three terms of (1) contribute the integer $230AB-40A-1$. Each Gram term is added at $(i,i+s,j,j+s)$ with multiplicity one or two as in $F$. All variables are nonnegative, so downward rounding preserves lower bounds.

Group ordered entries by the 70 sorted tuples. Multiply each group sum by the product of the factorials of its repeated-index counts. This gives $4!$ times the entry of the symmetric four-linear form of $2500Q$ in the standard basis, scaled by $10^6$ and rounded only downwards. Positivity of all entries proves positivity on the simplex spanned by the basis. Homogeneity extends it to the orthant.

If a test is inconclusive, bisect the simplex along a longest edge. In each half replace one endpoint by its midpoint with the other. For an entry containing $k$ copies of the replaced endpoint, multilinearity gives the new entry as the sum of the old entries with $j=0,\ldots,k$ copies substituted, weighted by $\binom kj/2^k$. Function floorpow rounds the result toward minus infinity. The two children cover the parent. Success requires strict positivity of every entry at every leaf. Any unresolved node at depth 25 fails the check.

The integer components of $50R$ have absolute values at most 40 and 10. The bounds for $2500G$ are 52,500 and 21,000. Each ordered tuple receives at most one Gram entry with factor at most two. Even after symmetrization and scaling the entry magnitudes are below $5.1\cdot10^{12}$. Midpoint numerators gain at most a factor of sixteen. Coordinates start at scale $2^{25}$, giving integral midpoints up to depth 25 and squared distances at most $5\cdot 2^{50}$. These operations fit in signed 64-bit integers. Unscaled pair products and counts fit in signed 32-bit integers.

The calculation verified 175,000 of 175,000 quartics in 88,879,750 nodes with maximum depth 13. A second build with undefined-behavior checks returned the same counts. The [separate audit](audit.py) checks orbit sizes by explicit orbit generation and compares the formulas with direct Pauli sums on 72 sample states. Those floating-point tests are diagnostics only.

## Perturbations outside the family

Set $\rho=cc^*$, $\rho'=c'c'^*$ and $r=\sqrt{1-|\langle c,c'\rangle|^2}$. The two nonzero eigenvalues of their difference when $r>0$ are $\pm r$. By Pauli orthogonality and the trace-norm bound, the change in the overlap vector satisfies
$$ \|\Delta W\|_2=5\sqrt2\,r,\qquad
 \|\Delta W\|_\infty\le2r,\qquad
 \|\Delta W\|_4\le\sqrt{10\sqrt2}\,r<4r\quad(r>0).$$
Remove the identity entry, which never changes. At the target bound the remaining fourth norm would be $(24/25)^{1/4}$. For nonconstant $C$ our bound puts it above $((24+1/20)/25)^{1/4}$. The difference of the fourth roots exceeds $1/2000$ because the derivative of $x^4$ is below four between them. The triangle inequality yields the claimed strict conclusion for $r\le1/8000$.

## Reproduction

From this directory use a C++17 compiler and Python 3.

~~~sh
clang++ -O3 -std=c++17 cubic.cpp -o ./verify-cubic
./verify-cubic
python3 -B audit.py
python3 -B check.py
~~~
