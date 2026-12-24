# 3. A shell average of the curvature

The key estimate in this section concerns an average in **one orientation**, with the color transported to a common frame. No assumption on the pressure or a rate of mixing is made. Constants may depend on the fixed cutoff function, frame conventions and moment orders.

## 3.1. The scalar kernel

Use the positive lattice Laplacian $\mathcal L=\sum_i\partial_i^*\partial_i$, $\partial_i f(x)=f(x+e_i)-f(x)$. Anticommutation of exterior multiplication and contraction, and commutation of scalar differences, give $\mathcal L=dd^*+d^*d$ slot by slot. Its fundamental solution $G$ on $\mathbb Z^4$ has multiplier $(\sum_i4\sin^2(k_i/2))^{-1}$ on the Fourier torus with normalized Lebesgue measure. This is integrable. For any fixed product of $j$ signed unit differences,
$$
                    |\nabla^j G(x)|\le C_j(1+|x|)^{-2-j}. \tag{10}
$$
Here and below Euclidean and maximum norms are interchangeable up to constants. To see (10), split near the origin with a smooth dyadic partition on annuli of radii $\rho$. Multiplier derivatives of order $l$ there are bounded by $C_{j,l}\rho^{j-2-l}$ including the cutoff. Integration, or integration by parts $M$ times in a coordinate with maximal $|x_i|$, bounds each coefficient by $C_{j,M}\rho^{j+2}(1+\rho |x|)^{-M}$. Sum with $M>j+2$. The smooth periodic part away from zero decays faster than any fixed power by the same argument.

Fix an even-in-each-coordinate smooth cutoff $\chi$ equal to one on the unit maximum-norm cube and zero off the doubled cube. For integers $L\ge8$ put
$$
 k_L(x)=\chi(x/L)G(x),\qquad \phi_L=\delta_0-\mathcal L k_L .
$$
The scalar weights $\phi_L$ have sum one, reflection symmetry and support in $L-1\le |x|_\infty\le2L+1$. They may be signed. By (10) and the difference product rule, $\|\phi_L\|_\infty\le C L^{-4}$, $\|\nabla\phi_L\|_\infty\le C L^{-5}$ and $\|\phi_L\|_{\ell^1}\le C$. These estimates use $\mathcal L G=0$ off zero and differences of the cutoff of order $j$ bounded by $C_j L^{-j}$.

Write $e^{ij}$ for the unit two-form slot of a fixed plaquette orientation $i<j$, and $\tau_y$ for translation of weights to center $y$. Set
$$
                   H_y^a(L)=F^a(\tau_y\phi_L\, e^{ij}).
$$
First choose the root at zero, and use the ordered tree with direction $i$ **first**. We claim
$$
            \|H_0^a(L)\|_p\le C_p(L^{-2}+r L^{3/2}) \tag{11}
$$
for all fixed even integers $p\ge2$. The same estimate holds for a tree rooted at the center of a translated shell. It also holds for any coordinate order or root within a fixed multiple of $L$ from that center, by the frame comparison below.

## 3.2. A third difference at scale $L$

On the $i$-axis put $d_0=10L+1$, $a_0=(d_0-1)/2$. Use the four centers with $i$ coordinates
$$
                -a_0-d_0-1,\quad -a_0-1,\quad a_0,\quad a_0+d_0 .
$$
They have common separation $d_0$. Let $f$ be the linear combination of their translated shell weights in slot $ij$ with coefficients $1,-3,3,-1$. Define $k=G*f$ componentwise, $g=d^*k$, $l=dk$. Then $f=dg+d^*l$, and
$$
 \|g\|_\infty+\|l\|_\infty\le C L^{-3},\quad
 \|dg\|_\infty\le C L^{-4},\quad
 \sum_x w_x(|g(x)|+|l(x)|)\le C L^{3/2}. \tag{12}
$$
Within a sufficiently large fixed multiple of $L$, convolve one difference of $G$ with $f$ or with a unit difference of $f$. The absolute sum of that kernel in the relevant ball is $O(L)$ by (10). Farther out, write each of the three long differences as the sum of $d_0$ translated unit differences and apply (10). The tail of $g,l$ is at most $C L^3 |x|^{-6}$, summable with the square-root weight with total cost $O(L^{3/2})$. An extra difference improves the far exponent by one. These estimates also justify (7) for this choice.

Let $Y=F^a(f)$. From (7), $Y=V_g+B$ with $\|B\|_p\le C_p r L^{3/2}$. The support of $f$ is within $O(L)$ of the root. By (8), (12) and the bounded absolute sum of $f$,
$$
                   \|D_g Y\|_{p/2}\le C_p(L^{-4}+r L^{-2}).
$$
Apply (5) to $Y^{p-1}$. Hölder gives
$$
 \|Y\|_p^p\le (p-1)\|Y\|_p^{p-2}\|D_gY\|_{p/2}
                       +\|Y\|_p^{p-1}\|B\|_p.
$$
Solving the quadratic, using $\sqrt r/L\le(L^{-2}+r)/2$, yields
$$
                        \|Y\|_p\le C_p(L^{-2}+r L^{3/2}). \tag{13}
$$

## 3.3. Removing the differences by odd reflection

Write $H_t=H_{t e_i}^a(L)$ in the **same** frame for all four centers. Their individual probability norms are equal. In fact translating the local root along axis $i$ changes its entire shell by a common conjugation, since the $i$ segments concatenate with cancellations. Translation invariance gives the same law of the vector length, and invariance at the root makes each vector law isotropic in the three colors.

For site reflection $\theta$ at $x_i=0$ put $X=3H_{a_0}-H_{a_0+d_0}$. It belongs to the future slice algebra in temporal gauge with time $i$. The initial $i$ transport disappears there and every other factor stays on that side. Reflection reverses the orientation of each square. More precisely
$$
                 \|\theta H_t+H_{-t-1}\|_p\le C_p r\sqrt L
                 \quad(t=a_0,a_0+d_0).
$$
For a face based at $x$ let $x'$ be its reflected base minus $e_i$. The reflected loop starts at $x'+e_i$, so the reflected transported product is $W_{(x',i)}^{-1}Q_{x'}^{-1}W_{(x',i)}$. This gives the minus sign on imaginary parts. The frame error follows from (4), Hölder, evenness of $\phi_L$ and its bounded absolute sum. Thus $\|X+\theta X\|_p\le\|Y\|_p+C_pr\sqrt L$.

Reflection positivity gives a reverse estimate. Take the real future function $J(X)=X|X|^{p/2-1}$. Then
$$
 2\|X\|_p^p\le\|J(X)+J(\theta X)\|_2^2
             \le C_p\|X+\theta X\|_p^2\|X\|_p^{p-2}.
$$
The second inequality uses oddness and the elementary difference bound for $J$ followed by Hölder. Use the linear version for $p=2$. The reverse triangle inequality gives $\|X\|_p\ge2\|H_0\|_p$. This proves (11). The sign comes from reflection in a side of the plaquette. Reflection perpendicular to its plane would not give this argument.

Finally a change of local root and coordinate order inside a box of size $O(L)$ changes the **vector** average, up to one common conjugation, by $O_{L^p}(rL^{3/2})$. To see this, express the alternative paths in the original tree gauge. Each path has length $O(L)$ and each transported link differs from one by $O_{L^{2p}}(r\sqrt L)$ by (4). Telescope, apply Hölder to the curvature and use $\|\phi_L\|_{\ell^1}\le C$. This proves the remaining assertion of (11). It will allow the joint comparison of two shells without assuming that their frames are independent.

[Replacement of a fixed local action](4-local.md)
