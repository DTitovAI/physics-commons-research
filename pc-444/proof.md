# How slowly can a current decay with four conductivity observables fixed?

Denis Titov, independent researcher, with OpenAI Codex assistance.

## Result and physical interpretation

Consider a positive Drude spectrum with distinct rates $r_j>0$ and weights $d_j\geq 1/20$ summing to one. Its normalized current is $J(t)=\sum_j d_j e^{-r_jt}$. The slope of $-\log J(t)$ tends to $x=\min_j r_j$ as $t$ increases. Fix the DC conductivity, total weight, and both components of the conductivity at frequency $s=3/5$ to the values of the equally weighted two-pole spectrum $(1/5,6/5)$.

The **greatest lower bound** on $x$ for two or three poles of arbitrary real rates and weights is the unique real zero $\xi$ of

$$3125x^3-700x^2+1455x-63=0,\qquad
0.04404888292063<\xi<0.04404888292065.$$

Every finite admissible spectrum lies strictly above $\xi$. Three-pole rational spectra approach it. Two poles alone fix the reference uniquely. The explicit rational three-pole spectrum in the submission has $x=89/2020$. Its decay time is $404/89$ times the reference decay time. Its rate exceeds $\xi$ by less than 0.024% of $\xi$. This example satisfies the participant file's digit limits. The exact optimum among encodings with those digit limits remains undetermined.

One can also put a finite upper bound on all three rates. For $r_j\le 2$ the minimum rises to $0.05937265031602\ldots$ and is attained. Thus even a narrow permitted range of rates produces a substantial ambiguity. These statements concern a positive relaxation model and four specified measurements. Inferring a microscopic inelastic rate in a particular material requires further information.

## Four measurements give four moments

Use $\sigma(\omega)=\sum_j d_j/(r_j-i\omega)$. The four prescribed observables in the order total weight, DC, real and imaginary optical conductivity at $s$ are

$$1,\qquad 35/12,\qquad 7/12,\qquad 11/12.$$

Put $w_j=d_j/[r_j(r_j^2+s^2)]$ and $m_i=\sum_j w_j r_j^i$. In the same order the four linear expressions are $m_3+s^2m_1,\ m_2+s^2m_0,\ m_2,\ sm_1$. They determine

$$(m_0,m_1,m_2,m_3)=(175/27,55/36,7/12,9/20).$$

For two nodes the monic quadratic $q(t)$ vanishing on the nodes is orthogonal to $1,t$ in this measure. Its coefficients are determined uniquely because $M=\left(\begin{smallmatrix}m_0&m_1\\m_1&m_2\end{smallmatrix}\right)$ is positive definite. Substitution gives $q(t)=(t-1/5)(t-6/5)$. The first two moments fix both weights, recovering the reference.

## Lower bound from the mass of one atom

Write $v=(1,x)^T$. Removing the slow atom leaves a positive measure, so $M-w_x vv^T\succeq0$. Applying this inequality to $M^{-1}v$ yields

$$w_x\le L(x)=\frac{\det M}{m_2-2m_1x+m_0x^2}
=\frac{625}{4(700x^2-330x+63)}.$$

Hence $1/20\le d_x\le D(x)=x(x^2+s^2)L(x)$. On subtracting $1/20$ the numerator over the positive denominator $20(700x^2-330x+63)$ is exactly the cubic in the result. Its derivative is positive on the real line. At $x=\xi$ equality would give a singular moment matrix for the remaining measure. A nonzero linear polynomial would have to vanish on every remaining atom. This leaves at most two distinct nodes in total, which force the reference. Since $\xi<1/5$, equality is impossible. The bound uses only positivity, the slow atom's weight and the four moments. It also holds with more channels.

## Sharpness and spectra approaching the limit

Choose outer nodes $x,z$ and define
$$ y=\frac{m_3-(x+z)m_2+xz m_1}{m_2-(x+z)m_1+xz m_0}.$$
For each $e$ in $\{x,y,z\}$ let $i,j$ be the other two nodes and put
$$w_e=\frac{m_2-(i+j)m_1+ijm_0}{(e-i)(e-j)},\qquad d_e=e(e^2+s^2)w_e.$$
Lagrange interpolation gives the prescribed moments of orders zero through two. The definition of $y$ makes the prescribed moment functional vanish on $(t-x)(t-y)(t-z)$, so the same nodes and weights also give the third moment. Dividing polynomials by that cubic is an equivalent direct verification.

For $x$ in a neighborhood of $\xi$ and $z\to\infty$, the middle node tends to $Y=(m_2-xm_1)/(m_1-xm_0)$. Substitution gives $w_x\to L(x)$, $w_y\to m_0-L(x)$, and $d_z\to1-D(x)-(m_0-L(x))Y(Y^2+s^2)$. At $\xi$ the limiting middle and fast physical weights are about 0.74005 and 0.20995. For example, throughout the rational enclosure of $\xi$ in the first section, direct interval evaluation puts $Y$ between 0.415 and 0.416 and the middle weight between 0.739 and 0.741. At $\xi$ the slow weight equals 0.05, so both remaining weights strictly exceed 0.05. By continuity this remains true nearby. For rational $x>\xi$ sufficiently close to $\xi$, $D(x)>1/20$ as well. Choosing sufficiently large rational $z$ preserves all three strict inequalities and $0<x<y<z$. This supplies a family approaching the lower bound with exact rational measurements.

The submitted member takes $x=89/2020$, $z=16347/10$, giving $y=1167/2810$. The large value of the fast rate is explicit. The calculation below quantifies what changes if it is excluded.

## A sharp bound with a maximum available rate

Suppose $r_j\le R$ with $R>6/5$. Replace the auxiliary measure by $(R-t)\sum w_j\delta_{r_j}$. Its first moment matrix is
$$M_R=\begin{pmatrix}R m_0-m_1 & R m_1-m_2\\R m_1-m_2 & R m_2-m_3\end{pmatrix}
=\begin{pmatrix}a&b\\b&c\end{pmatrix}.$$
It is positive definite, as can be seen by evaluating on the two reference nodes. Removing the atom at $x$ now gives
$$d_x\le\frac{x(x^2+s^2)(ac-b^2)}{(R-x)(c-2bx+ax^2)}.$$
Indeed $x\le 1/\sigma(0)=12/35<R$. Equality forces the remaining support below $R$ to have at most one node, since the residual $2\times2$ matrix is singular. In particular the three-node quadrature with $z=R$ attains this mass bound whenever its weights are admissible.

At $R=2$ the condition that the right side be at least $1/20$ reduces to
$$28675x^3-15020x^2+13827x-774\ge0.$$
The denominator is $20(2-x)(6175x^2-2670x+387)>0$. The derivative of the cubic is strictly positive. Its root $x_*$ lies between $0.05937265031602$ and $0.05937265031603$. At that root the construction gives $y=3(445x_*-129)/[5(1235x_*-267)]$ and $x_*<y<2$. The weights lie at $1/20$, between 0.603 and 0.606, and between 0.344 and 0.347, respectively. These rational interval tests and both cubic sign changes are reproduced by the accompanying code. The construction attains the lower bound. Equality also fixes the quadrature and hence the spectrum up to ordering. A small rational control takes $x=3/50$ and $z=2$.

## Relation to previous work

Wang et al. discuss the two-Drude model underlying the reference. Damböck gave a finite-frequency feasibility test on a proposed interval, an example hiding a fast pole, and an upper bound on an integral rate from intraband spectral weight. Grabovsky treats the wider Stieltjes inverse problem. The moment-matrix atom bound and quadrature are classical tools. The results above apply them to minimize the *slowest* rate with a lower limit on each channel's weight and these four specific data. [Wang et al.](https://arxiv.org/abs/2012.12800) · [Damböck's optical analysis](https://github.com/misterjac/physics-commons-pc444/blob/369c5a164c858d9d210505f61ffbeb21cfade675/optics.md) · [Grabovsky](https://arxiv.org/abs/2101.02775) · [NIST DLMF on quadrature](https://dlmf.nist.gov/3.5)
