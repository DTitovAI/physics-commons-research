# 2. Curvature in a tree frame and a local score

Use [section 1](1-reflection.md). We adapt the local quaternion identities of [Yu, issue 4594, sections 3–5](https://raw.githubusercontent.com/hmyuuu/OP/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C6/proof.md). The square-root weight below and the estimates for the twice-differentiated local score will matter.

## 2.1. Frames

Choose a root and a permutation of the four axes. Let $R_x$ be the product from the root to $x$ in that order, using signed straight segments. For an edge $e=(x,i)$ and face $p=(x,ij)$ with loop first in direction $i$ then $j$, write
$$
 W_e=R_x U_e R_{x+e_i}^{-1},\quad Q_p=R_x U_p R_x^{-1},\quad
 F_p=r^{-1}\operatorname{Im}Q_p,\quad A_p=\beta(1-P_p).
$$
The field is a three-component real vector and $A_p$ is a local action. Use $|x|_1$ relative to the root and $w_x=(1+|x|_1)^{1/2}$. For every fixed finite moment order $p_0$,
$$
 \|F_p\|_{p_0}+\|A_p\|_{p_0}\le C_{p_0},\qquad
                      \|W_e-1\|_{p_0}\le C_{p_0} r w_x. \tag{4}
$$
The first bound follows from (3) and $A_p=|Q_p-1|^2/(2r^2)$. To prove the second move the last unit step of the path to $x$ followed by $e$ past the later coordinate segments. At most three strips of width one arise. The transport factors before and after each swap preserve length. The same bound holds for inverse traversal. Any product of a bounded number of transported links near $x$ obeys the same estimate. In particular the result holds for every face prefix in that frame.

For vectors in the imaginary quaternion space use a fixed orthonormal basis $I_a$, $a=1,2,3$. At edge $e=(x,i)$ let $D_e^a$ differentiate along multiplication on the left by $\exp(sr R_x^{-1}I_a R_x)$ at $s=0$. If the root path to $x$ uses $e$, its last step is $e^{-1}$, so $R_x=B U_e^{-1}$ and this is right multiplication by $\exp(sr B^{-1}I_a B)$ with $B$ independent of $U_e$. In both cases the single-link derivative has zero Haar divergence. Thus, for a finite real edge field $g$, set
$$
 D_g=\sum_e g_e D_e^a,\qquad V_g=D_g S,\qquad
                 \mathbb E V_g H=\mathbb E D_g H . \tag{5}
$$
Here and below the direction $a$ is fixed in each use. $D_g S$ differentiates only the terms meeting the support of $g$ in the sum of the $A_p$. Equation (5) follows by conditional integration by parts for smooth local $H$. It makes no use of an infinite action integral.

## 2.2. Quantitative identities

Write $\sigma_{pe}$ for the incidence of an edge on a face, $d$ for the forward cubical coboundary and $d^*$ for its counting adjoint. Orient the basis faces by increasing indices. With $L_{pe}$ the product of the $W$ links in the prefix from the face base to the positive tail of $e$ (including the inverse edge if it is traversed in reverse), set $J_{pe}=\operatorname{Ad} L_{pe} I_a$. Then
$$
 V_g=\sum_{p,e\in\partial p}\sigma_{pe}g_e\,J_{pe}\cdot F_p .
$$
Indeed in a loop derivative with its outer frame held fixed one inserts $r\sigma_{pe}J_{pe}$ immediately before $Q_p$. The scalar part of the product of two imaginary quaternions is minus their dot product. Hence for each edge or cube based at $x$,
$$
 \|(d^*F^a)_e-D_e^a S\|_{p_0}+
                 \|(dF^a)_{\rm cube}\|_{p_0}\le C_{p_0} r w_x. \tag{6}
$$
For the first bound apply (4) to each prefix and use Hölder. For the second compare three-step paths across the cube in the cycle of orders $ijk,jik,jki,kji,kij,ikj,ijk$. The product of successive path ratios telescopes to one. Each ratio is an oriented face or its inverse conjugated by a prefix of length at most one. The signed sum without the prefixes is, up to global sign, the coboundary. The norm of the product of unit quaternions minus one minus the sum of the increments is at most the sum of pairwise products of their chord lengths, by telescoping. After division by $r$, the quadratic error is $O_{L^{p_0}}(r)$ and stripping the prefixes costs $O_{L^{p_0}}(r w_x)$ by (4). This proves (6).

For a two-form $f$ write $F^a(f)=\sum_p f_p F_p^a$. If $f=dg+d^*l$ then
$$
 F^a(f)=V_g+B,\qquad
 \|B\|_{p_0}\le C_{p_0}r\sum_x w_x\big(|g(x)|+|l(x)|\big). \tag{7}
$$
This follows by summation by parts using (6), with a harmless constant for the finite slots. Fields $g,l$ with finite weighted sum are also allowed. The series of local scores then converges in every finite probability norm by (4), and (5) for fixed cylinder tests follows by truncation. Each test sees only finitely many edges in its derivative.

Here are two derivative estimates. For a face $p$ based at $x$ and any color $c$,
$$
 \|D_g F_p^c-\delta_{ac}(dg)_p\|_{p_0}
 \le C_{p_0} r\left(w_x\sum_{e\in\partial p}|g_e|
                 +\sum_{e\text{ on path to }x}|g_e|\right). \tag{8}
$$
Each direct contribution is the imaginary part of $J_{pe}Q_p$ times the signed coefficient. Differentiation of the frame gives a commutator with $r I_a$ multiplied by the signed path sum of $g$. In fact differentiating any tree path gives that signed sum times $rI_a R_x$, since every prefix follows the same tree, including for backward steps. Equations (3) and (4) now give (8).

For the **same** color the following stronger estimate holds:
$$
 \|D_g F_p^a-(dg)_p\|_{p_0}
 \le C_{p_0} r^2 w_x^2 \sum_{e\in\partial p}|g_e|,\qquad
 \|D_g V_g-\|dg\|_{\ell^2}^2\|_{p_0}
 \le C_{p_0} r^2\sum_{e=(x,i)}w_x^2 |g_e|^2. \tag{9}
$$
For the first estimate the frame commutator has zero $a$ component. The direct contribution along $I_a$ uses $I_a\cdot J_{pe}=1-|I_a-J_{pe}|^2/2$. The cross product term has size at most $|I_a-J_{pe}|\,|\operatorname{Im}Q_p|$. The scalar part differs from one by $r^2 A_p$.

For the second estimate note that $D_g(R_x^{-1}I_aR_x)=0$, even at a tree edge. Thus the twice-differentiated scalar action on a face can be evaluated with fixed axes. After moving the unchanged links to the right, the changed word in that fixed frame is the ordered product of the factors $\exp(sr\sigma_{pe}g_eJ_{pe})$ times $Q_p$. Its negative real second derivative divided by $r^2$ has diagonal terms $g_e^2 P_p$ and for each ordered pair in traversal order an off-diagonal term
$$
 2\sigma_{pe}\sigma_{pe'}g_eg_{e'}\left[
 (J_{pe}\cdot J_{pe'}) P_p+
 (J_{pe}\times J_{pe'})\cdot\operatorname{Im}Q_p\right].
$$
The bracket differs from one by $O_{L^{p_0}}(r^2 w_x^2)$ using the squared difference of unit axes and (4). Sum over faces, using bounded edge incidence and $2|g_e g_{e'}|\le g_e^2+g_{e'}^2$. This proves (9) for finite $g$, the only case needed for its second part.

[Shell averages and odd reflection](3-shell.md)
