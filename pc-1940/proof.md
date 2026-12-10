# When the electromagnetic power-balance relaxation is exact, and a passive family with an unbounded gap

## Model and public question

[PC-1940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1940) asks when a local conservation-law relaxation gives the physical optimum. We treat finite scalar ports or binary polarization pixels at one frequency. With a fixed complex matrix $Z$, incident vector $s$ and unknown currents $p$, impose **both** real and imaginary parts of

$$\bar p_i ((Zp)_i-s_i)=0\quad (1\le i\le n). \tag{1}$$

These are the scalar form of the local complex power balance: at each pixel either the polarization is zero or its material equation holds. The lifting allows $m\in\mathbb C^n$ and $X=X^*$ with

$$\begin{pmatrix}1&m^*\\m&X\end{pmatrix}\succeq0,\qquad (ZX)_{ii}=s_i\bar m_i. \tag{2}$$

An actual field has $(m,X)=(p,pp^*)$. In the scattering convention below strict passivity means $-\operatorname{Im}Z=-(Z-Z^*)/(2i)\succ0$. The results cover this scalar finite-port model. An arbitrary continuous three-dimensional dielectric or an arbitrary vector discretization need not have this structure.

The full-support spectral certificate and dimension-independent weak-coupling guarantee for **extinction** were already given by Jacob Damböck, including the normalized sufficient radius 1/5. We independently recovered this special case, then found his earlier submission. We credit that result to Damböck. The question studied below is the intensity in the differential output modes, for any number of ports, arbitrary positive drive weights and a reciprocal common coupling. [Earlier submission #424](https://github.com/OpenRSI-Foundation/physics-commons/issues/424) and [its pinned proof](https://github.com/misterjac/physics-commons-pc1940/blob/95b14eea1166273940ab65614d8e831d39821268/proof.md).

## An exactly solvable family for an intensity objective

For $n\ge2$ take a real coupling $-1/(n-1)<r<1$ and $M=(1-r)I+r\mathbf1\mathbf1^*$. Set $Z=-iM$, $s=\mathbf1$. The longitudinal and transverse eigenvalues of $-\operatorname{Im}Z=M$ are $D_0=1+(n-1)r$ and $B=1-r$, both strictly positive. The model is reciprocal. With $p=ix$, (1) becomes $\bar x_i((Mx)_i-1)=0$. The objective is total port contrast

$$J(x)=\sum_{i<j}|x_i-x_j|^2=n\|P_\perp x\|^2,$$

where $P_\perp$ removes the common mode. Up to the scalar $n$ this measures the intensity in the orthogonal output modes. For $0\le r<1$ the real impedance form $M$ also describes identical private resistances $1-r$ in series with a common return resistance $r$, giving powers in the chosen complex scattering convention after the phase normalization. The argument requires a finite passive port system, without a free-space layout assumption.

**Physical optimum.** On a support of $k$ occupied ports their field entries all equal $1/(B+rk)$, by invertibility of the principal submatrix. Hence

$$J_{\rm phys}=\max_{k=0,\dots,n} f(k),\qquad f(k)=\frac{k(n-k)}{(B+rk)^2}. \tag{4}$$

At $k=0$ define $f=0$. On $[0,n]$ the denominator is positive. The unique continuous maximum is at $x_*=nB/(2B+nr)$, with $0<x_*<n$. The best integer lies among its floor and ceiling, as follows by differentiation.

**SDP and dual optimum.** For normalized $e=\mathbf1/\sqrt n$, write $a=e^*Xe$ and $t=\operatorname{tr}(P_\perp X)$. Summing the local equalities gives $D_0a+Bt=\operatorname{Re}(\mathbf1^*m)\le\sqrt{na}$. The last step follows from $X\succeq mm^*$. Completing a scalar square yields $J_{\rm SDP}=nt\le n^2/(4BD_0)$. To attain it use

$$m=\mathbf1/(2D_0),\quad X=\frac{n}{4D_0^2}ee^*+\frac{n}{4BD_0(n-1)}P_\perp.$$

Here $X-mm^*\succeq0$ and *each* $(MX)_{ii}=1/(2D_0)=\bar m_i$. A positive mixture of the zero design and the $n$ single-port designs gives a strictly positive augmented moment matrix: the corresponding augmented vectors span the entire space. This gives Slater feasibility, so the Lagrangian relaxation has the same optimum. This continuous optimum equals $f(x_*)$; the exact loss from any integer $k$ is

$$\frac{n^2}{4BD_0}-f(k)=\frac{[nB-(2B+nr)k]^2}{4BD_0(B+rk)^2}. \tag{5}$$

Thus the relaxation is exact **if and only if $x_*$ is an integer**. Equivalently its exactness couplings inside the passive interval are $r=(n-2k)/(n+(n-2)k)$, $k=1,\ldots,n-1$. For example, three ports at $r=1/4$ give physical and SDP value $2$. At $r=3/4$ the physical optimum is $2$ and the SDP gives $18/5$, an 80% overestimate.

As $r\uparrow1$ the physical value tends to $n-1$ (the best single occupied port), while the SDP value diverges as $n/[4(1-r)]$. Even at fixed $n$ there is no finite multiplicative approximation guarantee from strict passivity and reciprocity alone in this family. The passivity margin $1-r$ tends to zero in this limit. For a readout scaled to the actual dissipated power in the transverse eigenmodes, use $(B/n)J$. This is at most total dissipation for physical fields, and multiplies both optima by the same positive constant. In this normalization the relaxed limit is $1/4$ while the physical transverse power tends to zero.

## All illumination weights and the exact gap

Let $w_i>0$, $W=\sum_i w_i$, $u_i=\sqrt{w_i}$, $b>0$, $r\in\mathbb R$, $b+rW>0$. Use $Z=-i(bI+ruu^*)$ and incident field $u$. With $p_i=iu_i y_i$, the normalized local constraints and the objective are

$$\bar y_i (b y_i+r\textstyle\sum_jw_jy_j-1)=0,\qquad
J=\sum_{i<j} w_iw_j |y_i-y_j|^2.$$

Thus rational weights give rational design data in normalized variables. Set

$$m_0=\max(0,2\max_iw_i-W),\qquad
z_0=\frac{|r|W^2}{2b+rW},\qquad
G(z)=\frac{W^2-z^2}{(2b+rW-|r|z)^2}.$$

Then

$$U_{\rm SDP}=G(\max(m_0,z_0)),\qquad
P_{\rm phys}=\max_{S\subseteq[n]}G\!\left(\left|W-2\sum_{i\in S}w_i\right|\right). \tag{6}$$

The Lagrangian bound equals $U_{\rm SDP}$. An optimal moment matrix can always be chosen with real rank at most two. If $z_0\le m_0$ and $m_0>0$, the dominant port opposing all other ports achieves equality. In every case, including $r=0$ and $m_0=0$, the necessary and sufficient criterion is that the maximizing imbalance $\max(m_0,z_0)$ occur in the displayed subset list.

**Proof.** All normalized data are real, so a feasible complex lift can be averaged with its conjugate to give a real lift with the same objective. Represent it by Gram vectors $e,Y_1,\dots,Y_n$ in a real Euclidean space, with $\|e\|=1$. The vector $e$ supplies first moments and the $Y_i$ supply second moments. Write $T=\sum_iw_iY_i$ and $Q=e-rT$. The local equalities are $b\|Y_i\|^2=Y_i\cdot Q$, equivalently

$$\|2bY_i-Q\|=\|Q\|.$$

The case $Q=0$ would force all $Y_i=0$ and then $e=0$, impossible. Set $q=\|Q\|$, $v_0=Q/q$, $v_i=(2bY_i-Q)/q$. All $v$'s are unit vectors. Conversely choose any such vectors, set $t=\sum_iw_iv_i$, and take

$$q=\frac{2b}{\|(2b+rW)v_0+rt\|},\quad
Y_i=\frac{q}{2b}(v_0+v_i),\quad e= qv_0+rT.$$

The denominator is positive since $2b+rW>|r|W$. This gives a unit $e$ and a feasible lift. The variance identity $\sum_{i<j}w_iw_j\|v_i-v_j\|^2=W^2-\|t\|^2$ then gives

$$J=\frac{W^2-\|t\|^2}{\|(2b+rW)v_0+rt\|^2}.$$

At fixed $z=\|t\|$ the best orientation of $v_0$ gives $G(z)$. All resultant lengths $z\in[m_0,W]$ are available in a plane: the ordered vector angles form a connected set; their maximal resultant is $W$; their minimum is zero if sides of lengths $w_i$ close a polygon and otherwise is the excess of the longest side. The polygon claim also follows inductively: adding a segment $w$ to a resultant interval $[l,h]$ gives the interval $[\max(0,l-w,w-h),h+w]$. The same plane suffices for $v_0$, including when $t=0$. Since the sign of $G'(z)$ in the open interval equals that of $|r|W^2-(2b+rW)z$, its maximizer is as claimed. A rank-one real lift has every $v_i$ equal to a sign times the same unit vector; choosing both signs for $v_0$ is equivalent to exchanging a subset and its complement. These give the subset list. The true complex fields yield the same list, since on a nonempty support they are the real normalized values $y_i=1/(b+r\sum_{j\in S}w_j)$. Finally the zero and singleton designs again give Slater feasibility. This proves (6).

**Computational consequence.** Even with $b=1$ and $r=0$, deciding exactness for positive integer weights is weakly NP-complete. On inputs with $\max w_i\le W/2$ condition (6) is exactly the classical PARTITION question. An input with a more-than-half weight is a known no-instance of PARTITION and maps to the fixed inexact instance $(1,1,1)$. For the exactness decision, a dominant weight or an explicit balanced subset verifies a yes-instance in polynomial time. Integer subset-sum dynamic programming is pseudopolynomial. The connection with weighted cuts is classical; the result here describes precisely how the physical balance constraints and a nonzero collective impedance deform that partition condition.

## Relation to existing results

The physics of complex power bounds and the use of SDP lifting are established. Damböck's [#424](https://github.com/OpenRSI-Foundation/physics-commons/issues/424) supplies a broader certificate for candidate designs, a sufficient weak-coupling condition for extinction, and a two-port extinction gap. [#195](https://github.com/OpenRSI-Foundation/physics-commons/issues/195) and [#202](https://github.com/OpenRSI-Foundation/physics-commons/issues/202) certify reflected-power gaps in specific Maxwell slabs. Our claims concern (4)–(6), including an exact formula at arbitrary port count and an unbounded multiplicative contrast gap in a passive finite-port family. They give a partial answer to the public structural question; the site's registered Lean milestone is about weak-coupling extinction.

[Chao et al., physical limits on electromagnetic response](https://arxiv.org/abs/2109.05667). [Molesky et al., inferring structure via duality](https://arxiv.org/abs/2504.14083). [Binary photonic designs and sparse QCQPs](https://pubmed.ncbi.nlm.nih.gov/39742498/). [Goemans and Williamson, the vector relaxation of MAX-CUT](https://doi.org/10.1145/227683.227684).
