# II. Initial data and smoothing on a short lattice-time interval

Here and in [III](3-dissipation.md) take $a=1$, so $Q=H-1$ and time is $s$. All constants are uniform for sufficiently large $\beta$ and $N\ge4\beta$. Norms with a subscript $p$ are probability norms. Local quantities at any one vertex have the same norm by translation invariance. Write $f(x)=\max_{ij}|Q_{ij}(x)|$ and use a star for the maximum in a fixed enlarged neighborhood. Its radius can increase a fixed number of times. Constants may depend on the fixed neighborhood and the indicated moment order.

## 1. Fixed moments

We use [Yu #4736, (26)](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-D11/proof.md), with one weight $\beta/4$. At time zero it gives
$$
 \mathbb E_\beta \exp(\beta |Q_{ij}|^2/8)\le 2^{3/4}.
$$
A change of signed orientation only moves the base and takes an inverse or conjugate. In particular $\|f(0,x)\|_p\le C_p/\sqrt\beta$ for each fixed $1\le p<\infty$.

Put $S=\beta^{2/7}$. We claim
$$
 \sup_{0\le s\le S}\|f(s,x)\|_p\le C_p/\sqrt\beta. \tag{6}
$$
The polynomial equation in [I](1-calculus.md), $f\le2$ and the norm inequality for orthogonal transport give, with upper right derivative at zeros,
$$
 (\partial_s-\Delta)|Q_{ij}|\le C f_*^2.
$$
For a fixed site take the event that all initial $f$ within distance $\lfloor\beta\rfloor$ are at most $y_0=\beta^{-1/3}$. Its failure probability is at most $C(1+\beta)^4\exp(-c\beta^{1/3})$. On $[0,S]$, $y'=C y^2$, $y(0)=y_0$ has $y\le 2y_0$. For $h_{ij}=(|Q_{ij}|-y)_+$ the upper right derivative is bounded above by $C'\max_{kl}(h_{kl})_*$, using $f\le2$ to bound the difference of squares where positive. At strict negative excess the derivative is zero. The maximum of $h$ weighted by $\exp(-\mathrm{dist}(x,\cdot))$ therefore grows at rate at most a fixed constant times itself. Its initial value is at most $2\exp(-\lfloor\beta\rfloor)$ on the event. Thus throughout the interval, $f_*(s,x)\le 3y_0$ there. No union over all possible centers is required.

This gives $\|f_*^2\|_p\le C_p y_0\|f\|_p+O_{p,m}(\beta^{-m})$ for any fixed $m$, by the deterministic bound on the exceptional event. Integrate the scalar inequality against the probability heat kernel, take norms and sum the finitely many planes. Gronwall proves (6) since $y_0 S\to0$.

## 2. One difference in higher moments

Let $A=\sum_{ij}|Q_{ij}|^2$ and $B=\sum_{ij,\nu}|D_\nu Q_{ij}|^2$, summing over signed directions. The identities of I imply
$$
 (\partial_s-\Delta)A\le -B+C f_*^3,\qquad
 (\partial_s-\Delta)B\le C f_* B_* . \tag{7}
$$
For the second inequality we explain why there is no undifferentiated cubic source. At unit spacing, $|D_i T_w Q|\le C_w\sqrt{B_*}$ for each fixed transport word $w$. Indeed compare both terms with $Q$ by telescoping successive prefixes of the two words. Differencing the polynomial for $LQ$ therefore gives $O(f_*\sqrt{B_*})$. The differentiated commutator in (3) of I has the same bound by applying this observation to (2). The time commutator and the last term in (3) already contain a first difference. Apply (5) and discard the negative squares.

Write $P_s$ for ordinary heat and $b_p(s)=\|B(s,x)\|_p$. By (6), (7) and translation invariance,
$$
 \left\|\int_0^s P_{s-u} B(u)\,du\right\|_p
 \le \|A(0,x)\|_p+C_p s\beta^{-3/2}\le C_p/\beta .
$$
The norm is outside the integral. Integrate the second inequality of (7) from $u$ to $s$, then average $u$ on $[s/2,s]$ **before** taking norms. Positivity of heat, the last display and Hölder give
$$
 b_p(s)\le \frac{C_p}{\beta s}
       +C_p\beta^{-1/2}\int_{s/2}^s b_{2p}(v)\,dv .
$$
Use this twice and $b_{4p}\le C_p/\beta$ by (6). For $1\le s\le S$ the result is at most $C_p((\beta s)^{-1}+\beta^{-3/2}+s^2\beta^{-2})\le C_p/(\beta s)$ since $S^3\le\beta$. Use the crude bound at smaller times. In particular, from (1) of I,
$$
 \|D_i Q_{jk}(s,x)\|_4+\|G_i(s,x)\|_4
 \le C\beta^{-1/2}(1+s)^{-1/2}. \tag{8}
$$

## 3. A perimeter estimate used only at time zero

For every coordinate rectangle of integer sides $m,n\ge1$ in the periodic lift, with transporter $U_{\rm rect}$ at time zero,
$$
 \|U_{\rm rect}-1\|_2\le C\sqrt{(m+n)/\beta}. \tag{9}
$$
Here is the adaptation of [Titov #6817, Part I, (1)–(4)](https://github.com/DTitovAI/physics-commons-research/blob/0d61ff20f63021ad38ad96fdc71d6c5ece8fcc94/pc-141-ym-e4-perimeter-force/1-transfer.md). Use real quaternion coordinates throughout, so the single-step slice kernel is $K(X,Y)=\exp(\beta X\cdot Y)$ for the spatial links. This avoids any trace conversion factor. For $\max(m,n)>\beta$ use the deterministic bound 2.

For completeness, cut in the lag direction. Let $J=MKM$ on a spatial slice with product Haar, where $M$ multiplies by the square root of the spatial Gibbs weight, and let $T=J\Pi$ for spatial gauge averaging $\Pi$. The positive series of tensor powers of $X\cdot Y$ gives positivity, finite trace by the diagonal, and injectivity by polynomial density. $J$ commutes with $\Pi$. Set temporal links to identity except on a complementary seam by successively changing slice gauges. Integrating that seam inserts $\Pi$, yielding the marked endpoint density $J^j(X,Y)T^{N-j}(Y,X)/\mathrm{Tr}(T^N)$ at lag $1\le j<N$. For each component of a slice function $F$, the correlation at lag $j$ is a positive sum of $z^j$ with $z=\lambda_J/\lambda_T>0$, by expansion in the two eigenbases, with nonzero eigenvalues only. At lag zero this follows by Parseval. Since $1-z^j\le j(1-z)$, the mean square endpoint difference is at most $j$ times its one-step value.

For $F(X)=\mathbb E_\xi g(X+\xi/\sqrt\beta)$ with standard real Gaussian inputs the latter value is at most $\mathbb E_X\mathrm{Var}_\xi g(X+\xi/\sqrt\beta)$. Indeed the one-step density divided by $K$ is a positive semidefinite kernel. Integrate against it the Gram kernel of
$$
 z\mapsto e^{\sqrt\beta X\cdot z-\beta |X|^2/2}
             [g(z/\sqrt\beta-X)-F(X)]
$$
in standard Gaussian space. Completing the square gives $K$ times the common-noise covariance minus $K|F(X)-F(Y)|^2$, with the covariance bounded by the average of the two variances. Sum over real components. Gaussian Poincaré bounds the variance by the expected squared gradient divided by $\beta$.

Take a smooth radial cutoff of $z/|z|$ equal to this map near the sphere and zero near zero, of norm at most one. Its noise mean at $X_e$ is $\alpha X_e$ by symmetry, $\alpha=1+O(1/\beta)$ by Taylor expansion. Divide by $\alpha$ and conjugate for reversed links. Products on edge-simple paths have exactly the desired noise means by independence. At lengths $O(\beta)$ the products and each single-edge derivative have bounded norms. For the average transporter on a family of such paths with edge usage probabilities $p_e$, the mean square lag difference is consequently bounded by $C(j/\beta)\sum_e p_e^2$.

A single link and then the lag inequality on both axes yield the area bound $D(m,n)=\|U_{\rm rect}-1\|_2^2\le Cmn/\beta$. To recall the routing argument of #6817, spread a straight spatial line of length $m$ into lanes at two transverse offsets $u,v$ uniform in $[0,w-1]$, $w$ dyadic with $4(w-1)<m$. In the first $2(w-1)$ layers grow the two offsets one binary digit at a time. At stage $k=1,2,\ldots,w/2$ over powers of two, in $2k$ forward steps, take $k$ transverse steps before step $u\bmod k$ if its next bit is set, likewise at step $k+(v\bmod k)$ for the other offset, indexing from zero. Mirror at the far end. Every used stage edge specifies both low residues, through its layer and transverse coordinates. Each stage costs at most $4/k$ in squared usage. Including both ends the sum is $O(1+m/w^2)$. These paths are edge-simple and fit without wrap for the indicated sizes.

Interchanging two straight runs costs the square root of their rectangle bound in probability norm by norm invariance. Sort the two ends into transverse then longitudinal runs at entry, in reverse order at exit. Merge each successive stage into the three sorted runs with boundedly many swaps of lengths $O(k)$, costing $O(w/\sqrt\beta)$ in total by area. Two swaps with the central length-$m$ run restore the original path. First take $w$ comparable to $m$ with the required fit, using one for small $m$. Paying at both lag endpoints and using the averaged lag bound gives $D(m,n)\le C(m^2+n)/\beta$. Repeat with $w$ comparable to $\sqrt m$. For the two final swaps use this preliminary bound with the short side first, $D(h,m)\le C(h^2+m)/\beta$, $h<w$. The remaining end cost is $O(\sqrt{m/\beta})$ and squared usage is bounded. This proves (9).

[III. Heat averaging and dissipation](3-dissipation.md)
