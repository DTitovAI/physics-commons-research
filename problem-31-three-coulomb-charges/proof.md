# A short proof of the four-equilibrium bound for three Coulomb charges

## Statement and scope

Let $a_1,a_2,a_3$ be distinct points of $\mathbb R^3$, let all three real charges be nonzero, and set
$$
 V(x)=\sum_i q_i/|x-a_i|.
$$
There are at most four isolated critical points off the charges. For noncollinear locations all critical points are isolated. For collinear locations at most two are isolated. The bound four is attained by nondegenerate examples, both with three positive charges and with two positive charges and one negative charge.

This answers the three-charge part of Problem 31 by ruling out its requested fifth point. It gives no upper bound for four, five or six charges. The problem statement cites Tsai (2015) for three equal charges. [Gabrielov, Novikov and Shapiro, Theorem 1.5(b)](https://arxiv.org/abs/math-ph/0409009) give the benchmark upper bound 12 and discuss four. See also [Zolotov](https://arxiv.org/abs/2307.00312) and [Edelsbrunner, Fillmore and Oliveira, version 1](https://arxiv.org/abs/2501.05315v1) for general background. Only the ordinary three-dimensional Coulomb kernel is considered here. Sections 1–5 give a short independent argument. The revised Section 6 incorporates the [maintainer's correction](https://github.com/OpenRSI-Foundation/physics-commons/issues/5178#issuecomment-7961141698). See the [comparison with earlier work](review.md#comparison-after-submission) for the results attributed to Shiva Kintali, Moran and Cordella, and A. Uyar. No priority is claimed.

## 1. A plane test

First assume noncollinearity. At a critical point write $r_i=|x-a_i|$, $S=\sum_i q_i/r_i^3$. If $S=0$, the gradient equation gives an affine dependence of the three sites, which is impossible. Hence
$$
 \lambda_i=(q_i/r_i^3)/S,\qquad \sum_i\lambda_i=1,\qquad x=\sum_i\lambda_i a_i .
$$
In particular $x$ belongs to the plane of the triangle. All vectors and Hessians below are in this plane unless specified. Write $b_i=a_i-x$ and
$$
 M=\sum_i\lambda_i b_i b_i^T/r_i^2,\qquad
 \mathrm{tr}\,M=1,\qquad D^2 V=S(3M-I).
$$
The normal eigenvalue in space is $-S$. The planar trace equals $S$. Call a critical point exceptional if its planar Hessian is semidefinite, allowing definite matrices. Equivalently $M\succeq I/3$, since $3M-I$ has trace one. All other critical points are ordinary planar saddles. Changing every charge sign preserves this classification.

The main step will be to prove that at most one point is exceptional.

## 2. Curvature of a geometric mean

On any line segment of positive affine functions $l_i$ the geometric mean of three of them, with repetitions allowed, has nonpositive second and fourth derivatives. The fourth derivative is strictly negative wherever their three logarithmic slopes are not all equal.

Here is a local proof. At an arbitrary interior parameter, normalize each factor to one and use a displacement $s$. Write the three slopes as $m+d_i$ with mean $m$ and $\mathbb E d_i=0$, averaging over the three entries. Let $v,w,u$ be the second, third and fourth moments of $d$. With $X=s/(1+ms)$ the normalized mean is
$$
 (1+ms)\left(1-\frac v2 X^2+\frac w3 X^3+
       \left(\frac{v^2}8-\frac u4\right)X^4+O(X^5)\right),
$$
by expanding the mean of the logarithms and exponentiating. The quadratic coefficient is $-v/2$. For $v>0$ the quartic coefficient satisfies
$$
 -\frac{m^2v}{2}-\frac{2mw}{3}+\frac{v^2}8-\frac u4
 \le \frac{2w^2}{9v}+\frac{v^2}8-\frac u4
 \le -\frac u{36}-\frac{7v^2}{72}<0 .
$$
Indeed $w^2=(\mathbb E[d(d^2-v)])^2\le v(u-v^2)$. For $v=0$ the mean is affine locally.

For positive strengths $p=(p_1,p_2,p_3)$ on the same fixed triangle, now let $\lambda_i(x)$ be the affine barycentric functions on its open interior. Put
$$
 R=\sum_i\lambda_i |a_i|^2-|x|^2=\sum_i\lambda_i r_i^2,\qquad
 A_p=\sum_i p_i^{2/3}\lambda_i^{1/3},\qquad G_p=A_p^3 .
$$
Expanding the cube gives a positive combination of exactly the means just studied. Thus $G_p$ is concave and has strictly negative fourth derivative along every nonconstant interior line. In the term containing all three coordinates the logarithmic slopes cannot coincide, since the coordinates sum to one. Also $G_{p'}-G_p$ is nonnegative and concave for $p'\ge p$ componentwise, by comparing the coefficients term by term.

## 3. A comparison for two positive triples

For a positive triple $p$, let $V_p$ denote its potential. At any critical point $x$ we have $S>0$ and $x$ interior. Write $h=1/V_p(x)^2$. The function
$$
 F_{p,h}(y)=R(y)-hG_p(y)
$$
with $h$ held constant satisfies $F(x)=0$ and $DF(x)=0$. Indeed $r_i^2=S^{-2/3}p_i^{2/3}\lambda_i^{-2/3}$, $A_p=S^{2/3}R$ and $V_p=SR$. For displacement $z$ with $\ell_i=D\lambda_i[z]$,
$$
 DR[z]=\sum_i r_i^2\ell_i=h DG_p[z].
$$
Differentiating the cube twice and substituting these identities only at $x$ gives
$$
 -hD^2G_p[z,z]=\frac23\left(\sum_i r_i^2\ell_i^2/\lambda_i
       -\frac{(\sum_i r_i^2\ell_i)^2}{R}\right)=\frac23 z^T M^{-1}z .
$$
For the last equality, the expression in parentheses is the minimum of $\sum_i r_i^2 c_i^2/\lambda_i$ over $\sum_i b_i c_i=z$. The feasible line is $c=\ell+t\lambda$ since the two by three matrix with columns $b_i$ has rank two and kernel spanned by $\lambda$. Minimizing on the line gives the parentheses. Equivalently the minimizer has $c_i=(\lambda_i/r_i^2)b_i^TM^{-1}z$, as substitution and orthogonality to the kernel show. In particular $M$ is positive definite here.

Consequently at an exceptional point
$$
 D^2 F_{p,h}=-2I+\tfrac23 M^{-1}\preceq0 .
$$
Suppose two distinct exceptional points $x_j$ for positive triples $p^{(j)}$ on the same triangle satisfy
$$
 h_2G_{p^{(2)}}-h_1G_{p^{(1)}}\ \text{is nonnegative and concave}.
$$
This holds if the triples agree and $h_1\le h_2$, or if the heights $h_j$ agree and $p^{(1)}\le p^{(2)}$. Restrict $F_1$ to the segment from $x_1$ to $x_2$. At the first end its value and derivative vanish. At the second end it is nonnegative, since $F_1=F_2+(h_2G_{p^{(2)}}-h_1G_{p^{(1)}})$. Its second derivative is nonpositive at both ends by the Hessian calculation and concavity of the difference. Its fourth derivative is strictly positive inside by Section 2, as $R$ is quadratic. Its second derivative is therefore strictly convex and negative throughout the interior. Integrating twice contradicts the second endpoint value.

Ordering the two heights proves uniqueness of the exceptional point for a fixed positive triple. Equal endpoint curvatures or zero eigenvalues cause no problem.

## 4. Mixed signs by inversion at a level

Normalize to $q_1,q_2>0$, $q_3=-c<0$ and translate $a_3$ to the origin. At an exceptional point $S$ must be positive. Otherwise $\lambda_1,\lambda_2<0$ and testing $M$ perpendicular to $b_3$ contradicts $M\succeq I/3$. Now $\lambda_1\lambda_2\lambda_3<0$. With $D$ twice the unsigned triangle area,
$$
 \det M=\sum_{i<j}\frac{\lambda_i\lambda_j\det(b_i,b_j)^2}{r_i^2r_j^2}
 =\frac{D^2\lambda_1\lambda_2\lambda_3}{r_1^2r_2^2r_3^2}
   \sum_i\lambda_i r_i^2 .
$$
The determinant in each summand has magnitude $D|\lambda_k|$ for the remaining index. Since $\det M>0$, we have $R<0$ and $V(x)=SR=-m<0$.

Use inversion $y=x/|x|^2$, $a_i'=a_i/|a_i|^2$ for $i=1,2$. On the same inverted triangle for all contacts, define a positive potential
$$
 W_m(y)=\frac{q_1/|a_1|}{|y-a'_1|}+
        \frac{q_2/|a_2|}{|y-a'_2|}+\frac{m}{|y|}.
$$
For this fixed $m$, the identity $W_m(y)-c=|x|(V(x)+m)$ holds throughout the nonsingular region. At the selected point the bracket and its first derivative vanish. Thus $W_m=c$, the gradient vanishes and the planar Hessian transforms by an invertible congruence and a positive factor. This is an exceptional point for a positive triple. The images of the two nonzero sites and zero are still noncollinear.

Two distinct original exceptional points would produce two distinct inverted contacts, possibly with different $m$. Order them by $m_1\le m_2$. The strengths are then componentwise ordered and the heights are both $1/c^2$. The second comparison of Section 3 rules this out. In particular this argument does not assume that the original critical values coincide.

## 5. Counting, including the degenerate case

All ordinary planar saddles are isolated and have index $-1$. At a possible exceptional point there is a positive planar eigenvalue after the sign normalization. Choose an oriented orthonormal frame $(s,t)$ with $V_{ss}>0$ nearby. Locally $V_s=0$ is the analytic graph $s=\psi(t)$. The analytic function $g(t)=V_t(\psi(t),t)$ cannot vanish identically. Otherwise every point on a small arc would be critical with a tangent Hessian kernel and a positive transverse direction, contradicting uniqueness of the exceptional point. Thus the point is isolated. Its index is at most one. Indeed the orientation-preserving coordinates $(V_s,t)$ turn the gradient into $(u,H(u,t))$ with $H(0,t)=g(t)$. Replacing the second component by $g(t)$ through a linear homotopy creates no boundary zero on a small rectangle, since a zero requires $u=0$. The one-dimensional degree of $g$ is $-1,0$ or $1$ by its endpoint signs.

Each small circle around a charge has gradient winding number one. If $Q=\sum q_i\ne0$, the gradient on a sufficiently large circle has winding number one by the leading radial field. If $Q=0$, then $P=\sum q_i a_i\ne0$ by affine independence. For unit $e$ the gradient at $re$ has leading term
$$
 r^{-3}\big(P-3(P\cdot e)e\big)
$$
with uniform $O(r^{-4})$ remainder. With horizontal $P$ the leading vector divided by $|P|$ traces the circle centered at $(-1/2,0)$ of radius $3/2$ twice positively. Its winding is two. These expansions also bound the zero set away from infinity, and the charge singularities exclude small punctured disks. The isolated zeros in the remaining compact set are finite.

By additivity of planar winding number, the sum of the critical point indices equals the large winding minus three. If $k$ is the number of ordinary saddles, then $-k+i=-2$ or $-1$, where $i$ is the exceptional index or zero if absent. Thus $k\le3$ and there are at most four points in total. For zero total charge the bound improves to three.

## 6. Collinear sites

**Claim.** For three collinear charges there are at most two isolated equilibria.

Rotation takes every off-axis zero around a circle of zeros. It suffices to count axial zeros. Place the charges at $0,a,1$ with $0<a<1$. The axial field is
$$
E(x)=\sum_{s\in\{0,a,1\}}q_s\,\frac{x-s}{|x-s|^3}.
$$
Changing all signs and reflecting the axis preserve the count. Write $A,B,c>0$.

**Equal signs.** Take all charges positive. The field is strictly decreasing on each inner gap and has opposite limits there. Outside the sites its terms agree in sign.

**Signs $+,+,-$.** For strengths $A,B,-c$, the equation on the two exterior intervals is
$$
c=A((x-1)/x)^2+B((x-1)/(x-a))^2.
$$
The right side increases from $A+B$ to infinity on the left and from zero to $A+B$ on the right, so there is at most one exterior zero in total. On $(0,a)$ the equation is $c=B((1-x)/(a-x))^2-A((1-x)/x)^2$, with strictly increasing right side. On $(a,1)$ all field terms are positive.

**Signs $+,-,+$.** For strengths $A,-c,B$, a zero in $(0,a)$ satisfies
$$
c=(a-x)^2\left(\frac{B}{(1-x)^2}-\frac{A}{x^2}\right),
\qquad
A\left(\frac{1-x}{x}\right)^2+c\left(\frac{1-x}{a-x}\right)^2=B.
$$
The second equation has at most two solutions. The two ratios on its left are positive and strictly convex, with second derivatives $2/x^3$ and $2(1-a)/(a-x)^3$, respectively. Their squares are strictly convex as well. Reflection gives the same count on $(a,1)$.

The function $D(x)=A/x^2-B/(1-x)^2$ decreases strictly on $(0,1)$. A zero in the left gap requires $D<0$ and one in the right gap requires $D>0$. Hence at most one gap contains zeros.

A left-gap zero also requires $c<Ba^2$ since $0<(a-x)/(1-x)<a$. For $x<0$ or $x>1$, however, $|(a-x)/(1-x)|>a$, and an exterior zero requires
$$
c=A((a-x)/x)^2+B((a-x)/(1-x))^2>Ba^2.
$$
Thus a left-gap zero excludes all exterior zeros. Reflection gives the same exclusion for a right-gap zero.

Finally, if neither gap contains a zero, put $z=1/(a-x)$ on the two exterior intervals. Both map into $-1/(1-a)<z<1/a$. The equation is
$$
c=\frac{A}{(1-az)^2}+\frac{B}{(1+(1-a)z)^2}.
$$
The right side is strictly convex on the entire interval, including $z=0$. This bounds the combined exterior count by two, even when a root is multiple.

**Correction.** The [maintainer's review](https://github.com/OpenRSI-Foundation/physics-commons/issues/5178#issuecomment-7961141698) identified the reversed difference in the original left-gap equation and supplied the two-zero example and the opposite-sign test for the gaps. The [exact checks](axis.py) reproduce that example. The exclusion of simultaneous inner and exterior zeros above gives the two-point bound for the line.

## 7. Attainment

The attached submission contains two rational scalene triangles with sites $(-1,0,0),(1,0,0),(s,t,0)$. The positive example uses $(s,t)=(0.01,1.75)$ and charges $(1,1.01,0.999)$. The mixed example uses $(0.001,1)$ and $(1,1.001,-3.2)$. The benchmark checker certifies all four disjoint cubes in each example by its Krawczyk test. This proves attainment independently of the argument excluding five. The three-charge scoring component starts at five and consequently awards zero for these examples.
