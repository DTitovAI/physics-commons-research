# 2. A fixed traceless stress measurement

Let $v,w$ be smooth complex vector tests compactly supported in positive Euclidean time. Define
$$
 (Kv)_{ij}=\tfrac12(\partial_i v_j+\partial_j v_i)
                -\tfrac14\delta_{ij}\,\mathrm{div}\,v,\qquad h_v=\mathrm{div}\,v .
$$
For a symmetric traceless test $f$, set $f^\star(x)=R\overline{f(Rx)}R^t$. Reflect vectors by one factor of $R$ and scalars by none. Thus $K(v^\star)=(Kv)^\star$ and $\mathrm{div}(v^\star)=h_v^\star$. In the selected phase define the separated form
$$
 B_r(f,g)= r^8\!\int\! d^4x\,d^4y\, f^\star_{ij}(x)g_{kl}(y)
                  \langle T_{ij}(rx) T_{kl}(ry)\rangle.
$$
The origin is fixed. These are ordinary dimensionless shape tests, so in physical coordinates one smears with $f(X/r)$ without another power of $r$. Traceless smearing uses only the traceless part of $T$. Reflection of the time index matters.

## Exact reduction

On these disjoint supports integrate each symmetric-gradient piece by parts against its own stress. The chain factor $r$ multiplies a vanishing divergence in that slot. Applying this twice gives exactly
$$
 B_r(Kv,Kw)=\frac1{16}\int h_v^\star(x)h_w(y)\,P_r(x,y)\,d^4x\,d^4y.
$$
Each field subtraction proportional to the unit drops out by $\int h=0$. The full moment suffices. A connected version has the same asymptotics by section 1. In particular, if either divergence vanishes the full expression is exactly zero. The free translation stress of massless Maxwell fields is conserved and traceless, giving zero for every such packet, independently of ordinary Wick correlations of other composite fields.

For
$$
 Q(v,w)=\frac1{16}\int h_v^\star(x) h_w(y)|x-y|^{-8}\,d^4x\,d^4y
$$
we have $B_r(Kv,Kw)=a u^4 Q(v,w)+O(u^5)$. The error is bounded by the kernel remainder constant times $\|h_v\|_1\|h_w\|_1/16$ at fixed separated supports. In a common physical reconstruction representing the displayed reflection form, this is a statement about inner products. The analytic implication needs only the displayed correlations.

## Explicit choice and bound

Take $\phi(x)$ proportional to $\exp[-1/(1-64|x-e/2|^2)]$ inside $|x-e/2|<1/8$ and zero outside, with $\int\phi=1$. Choose $v=e\phi$ and set $B(r)=B_r(Kv,Kv)$, $q=Q(v,v)$. Since $v^\star=-e\,\phi(Rx)$, an integration by parts in each variable gives
$$
 q=\tfrac1{16}\int \phi(Rx)\phi(y)\,\partial_{z_e}^2|z|^{-8}\,d^4x\,d^4y
 =\tfrac12\int \phi(Rx)\phi(y)\big(10 z_e^2/|z|^2-1\big)|z|^{-10}\,d^4x\,d^4y,\quad z=y-x .
$$
Here $|z_e|\ge3/4$, $3/4\le|z|\le5/4$, so
$$
 0<\frac{13}{10}(4/5)^{10}\le q\le\frac92(4/3)^{10}.
$$
In particular $\operatorname{Re} B(r)\ge aq\,u^4/2$ eventually. This is an explicit packet without a limiting delta sequence. Its leading coefficient can be normalized to $a$ by dividing the measured form by the fixed geometric integral $q$.

## Independent conventional coefficient check

Use the conventional pure-gauge trace anomaly normalization $\theta=\beta(g)F^a_{ij}F^a_{ij}/(2g)$ with canonical free fields and $\beta(g)=-bg^3+\cdots$ in the corresponding color norm. See [Meyer, equations 2.2–2.6](https://arxiv.org/pdf/0806.3914#page=3) for the usual $SU(N)$ convention and [Zoller and Chetyrkin](https://arxiv.org/abs/1209.1516) for higher perturbative context. Keep the Casimir in section 1 when the color basis changes. The anomaly relation and one-loop coefficient are standard inputs to this **formal comparison only**.

Differentiate $\delta_{ij}/(4\pi^2|z|^2)$ at opposite endpoints to obtain the curvature two-point matrix per color in unordered pairs $i<j$. It is $\wedge^2(I-2\hat z\hat z^t)/(\pi^2|z|^4)$. Its squared matrix norm is $6/(\pi^4|z|^8)$. The ordered curvature square contributes a factor two at each end, and the connected Wick pairing another two. Thus the squared-field kernel is $48d/(\pi^4|z|^8)$. Multiplication by $b^2g^4/4$ yields $a g^4 |z|^{-8}$ and the disjoint Ward reduction gives $a q g^4$ for the packet. This calculation uses neither the trace limit nor graph coefficients from the matching run. A unit-linear scheme change preserves this first coefficient. The separate estimate on the measured run uses its own input trace limit and its remainder hypotheses. Agreement at this coefficient does not identify the two schemes to all orders.
