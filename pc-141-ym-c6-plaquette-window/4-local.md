# 4. A local replacement at both ends of the correlation

Write $p$ for one fixed plaquette based at $y$. In this section use a tree rooted at $y$. For $8\le L\le \beta^{1/7}$ let $g=d^*(\tau_y k_L\,e^{ij})$, $l=d(\tau_y k_L\,e^{ij})$ with the compact kernel of section 3. Then
$$
               dg+d^*l=\delta_p-\tau_y\phi_L\,e^{ij}.
$$
Both fields are supported within maximum distance $2L+2$ of $y$ and have size $\le C(1+|x-y|)^{-3}$ by (10). In dimension four,
$$
 \sum w_x(|g(x)|+|l(x)|)\le C L^{3/2},\qquad
 \sum w_x^2 |g(x)|^2\le C .
$$
For the second sum the radial majorant beyond one is $C\sum_{m\ge1}m^{-2}$.

For each color use the corresponding $D_g,V_g$ from (5) and set $Z_a=F_p^a-V_g$. Equations (7) and (11) give
$$
 \|Z_a-H_y^a(L)\|_4\le C r L^{3/2},\qquad
 \|Z_a\|_4+\|H_y^a(L)\|_4\le C L^{-2}. \tag{14}
$$
Here $rL^{7/2}\le1$. Let $J$ be any smooth cylinder external to the box of radius $2L+6$ about the center. Then $D_g J=0$. Two applications of (5) give the exact identity
$$
 \mathbb E (F_p^a)^2 J
 =\mathbb E\big[Z_a^2+2D_g F_p^a-D_g V_g\big]J . \tag{15}
$$
Indeed first take $H=F_p^a J$, and then $H=Z_a J$ in (5). The direction is the same in both operations. By (9) the last two terms in the bracket equal the deterministic $2(dg)_p-\|dg\|_{\ell^2}^2$ plus a remainder of $L^2$ probability norm at most $Cr^2$. No cross-color derivative enters.

The quaternion identity
$$
          A_p=\tfrac12\sum_a(F_p^a)^2+\tfrac12 r^2 A_p^2
$$
is exact. In view of (4), (14) and (15) there is a local proxy $B_y$ for $A_p$ such that
$$
 \mathbb E A_p J=\mathbb E B_y J,\qquad
 B_y=c_L+\tfrac12|H_y(L)|^2+E_y,\qquad
                    \|E_y\|_2\le C(r L^{-1/2}+r^2) . \tag{16}
$$
Here $H_y$ collects the three colors. Explicitly take one half of the sum over colors of the bracket in (15), plus $r^2 A_p^2/2$. All links and frame paths in this formula are in the stated box. The error uses $\|Z_a^2-(H_y^a)^2\|_2\le\|Z_a-H_y^a\|_4\|Z_a+H_y^a\|_4$. The proxy need only agree against exterior tests. No claim of a small $L^2$ distance to $A_p$ is made.

Let $p,q$ be parallel plaquettes of the same orientation with bases $y,z$ at maximum distance $t\ge64$. Choose $L=\lfloor t/8\rfloor$ and suppose $L\le\beta^{1/7}$. Their enlarged boxes are disjoint, since $4L+12<t$. Apply (16) first against the other plaquette and then against the first proxy, and also against constants. This gives equality of the covariance with the covariance of the two proxies. The centered norms of their leading shell terms are at most $C L^{-4}$, as are the error bounds. Hence
$$
 \operatorname{Cov}(A_p,A_q)
 =\tfrac14\operatorname{Cov}(|H_y(L)|^2,|H_z(L)|^2)
                +O\big(L^{-8}r L^{7/2}\big). \tag{17}
$$
The $r^2$ term is covered since $rL^{1/2}\le1$. Either squared length in (17) can be evaluated using a single common tree based at $y$, within the displayed error. Apply the last comparison of section 3 in the box of size $O(L)$ containing both centers. A common conjugation of one vector does not affect its length. This step uses the ratio $t/L$ bounded by a fixed constant.

[Moment comparison and the Maxwell kernel](5-covariance.md)
