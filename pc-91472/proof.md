# A sharp bound of three stationary nutation periods

Denis Titov · [PC-91472](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91472)

## Theorem and attribution

For $A,B,\gamma>0$, let $V(u)=u+\gamma u^2+A/(1-u)+B/(1+u)$ on $(-1,1)$, $h_0=\min V$, and $u_-<u_+$ the two turning points at energy $h>h_0$. Then the derivative in energy of
$$
 T(h)=\sqrt2\int_{u_-}^{u_+}\frac{du}{\sqrt{(1-u^2)(h-V(u))}}
$$
has **at most three zeros counted with multiplicity**. In particular the answer to the displayed question on the card is yes.

Xinglang Zhang and Zhiqing Cui [posed this question](https://github.com/OpenRSI-Foundation/physics-commons/issues/14318). Their [note, §§1–4](https://github.com/DelicateNorman/nutation-period-turns/blob/024c28cedc66ea6a1a7fddc2df6b7b6ff324a77e/proof.pdf) derives a sextic and obtains the upper bound five. Their Theorem 2 supplies sharpness of three, including $A=B=1/1000,\ \gamma=2$. I use their reduction below, specifying the normalization and counting argument to make its use checkable. The intermediate estimate is a **four-positive-root bound for their sextic over the full physical parameter range**. The proof is computer-assisted, with integer certificates for a continuous parameter cover.

## Comparison with earlier work

Xinglang Zhang and Zhiqing Cui announced a proof of the same sharp bound before this submission ([announcement on #14318](https://github.com/OpenRSI-Foundation/physics-commons/issues/14318#issuecomment-8203839030), 29 December 2026, 23:49 UTC). [Zhang and Cui’s proof](https://github.com/DelicateNorman/three-nutation-periods/blob/64761088457b5353b0f907661560e2427af56b55/proof.md) uses a real-root test with power sums and box subdivision. Both proofs pass through the four-positive-root bound on the same sextic. The present proof provides an alternative certificate using 17 Bernstein charts. Priority for the announced full bound belongs to Zhang and Cui.

## 1. Normalization at the well

There is a unique minimum by strict convexity and the endpoint blow-up. We may reflect the coordinate to put the minimizer at $m\in[0,1)$, allowing the linear term to change sign. Set $d=1-m^2$, $c=dV''(m)/2>0$, $t=(h-h_0)/c$ and $v=u-m$ in the chosen orientation. The normalized quartic is
$$
 F=(1-u^2)(h-V(u))/c=g v^4+\beta v^3-(1+t)v^2-2mtv+dt,
 \qquad g=\gamma/c .
$$
Indeed the constant-energy part has a double zero with quadratic coefficient $-1$. At either pole $F<0$, which at $t=0$ gives
$$
 -1/(1+m)+g(1+m)<\beta<1/(1-m)-g(1-m).
$$
Thus we may work on the larger parameter box
$$
 0\le m<1,\quad 0<a=gd<1,\quad -1<b<1,
 \quad d\beta=m(1+a)+b(1-a)=:M. \tag{1}
$$
There is no division by $m$. The period in these coordinates differs by a constant factor and an increasing affine change of energy.

The quartic invariants in the convention of Zhang–Cui §2 become
$$
 I=1+2xt+t^2,\qquad J=2+(6x-y)t+(6x-z)t^2+2t^3,
$$
$$
 x=1+3m\beta+6a,\qquad y=27d(4g+\beta^2),\qquad z=108g.
$$
For example the five terms of $J$ for coefficients $A_4,\ldots,A_0$ in descending order are $72A_4 A_2 A_0+9A_3 A_2 A_1-27A_4 A_1^2-27A_3^2 A_0-2A_2^3$.
Use primes in $t$ and form
$$
 L=4I^3-J^2,\quad D=2IJ'-3JI',\quad
 R=D\big(9I(I')^2-(J')^2-3L''\big)+3L'D'. \tag{2}
$$
Our $R$ is 36 times the expression in their (8) applied to the normalized invariants. Its leading term is $-72z^2t^6$. We have $L(0)=0$, $D(0)=-2y<0$, and $D$ has leading term $2zt^3$.

## 2. Why four roots suffice

We recall the analytic reduction. At each positive $t$ there are four simple real roots, one on each exterior side and two in the well. This follows from the signs at the poles and infinity and the two interior roots. For the leftmost root $l$ in the $v$ coordinate, $X=F_v(l)/(4(v-l))+F_{vv}(l)/24$ changes the integral to a cubic period with
$$
 P(X)=4X^3-IX/12-J/432.
$$
Indeed $P(X)=F_v(l)^2F(v)/(16(v-l)^4)$. The interval maps increasingly to the first gap of the cubic. Hence $I,L>0$ on $t>0$. If the cubic roots are $e_1<e_2<e_3$, set $s=(e_2-e_1)/(e_3-e_1)$ and $W=1-s+s^2$. Up to a positive constant, the period is
$$
 I^{-1/4}W^{1/4}K(s),\qquad
 Y=J/(2I^{3/2})=\frac{(1+s)(1-2s)(2-s)}{2W^{3/2}} ,
$$
where $K(s)=\int_0^{\pi/2}(1-s\sin^2\theta)^{-1/2}\,d\theta$. In particular $dY/ds<0$ and $W^{1/4}K(s)$ increases with positive derivative, since log convexity of $K$ gives $K'/K\ge1/4$ and $W+2s-1=s+s^2>0$. Log convexity follows by Hölder applied to the pointwise log-convex integrands.

Now $Y'=D/(4I^{5/2})$, so $T'<0$ if $x+t>0$ and $D\ge0$. Where $x+t\le0$, we have $D<0$. Indeed, if this interval occurs, $J'(0)<0$, $J''=12(x+t)-2z<0$ there, and $D'=2IJ''-I'J'-6J<0$ while $J\ge0$. After $J$ becomes negative the definition gives $D<0$ directly. Thus all period critical points lie in $\{t>0:D<0\}$ and at every positive zero of $D$,
$$
 L'=3I'L/I>0,\qquad R=3L'D'. \tag{3}
$$

For clarity, the differential identity used here is
$$
 (LT'/D)'=\frac{R}{36D^2}T\qquad (D\ne0). \tag{4}
$$
It follows from Zhang–Cui (6)–(8). In this notation the two periods of $1$ and $X$ against $dX/\sqrt P$ differentiate by the matrix with first row $(U,V)=(-L'/(12L),2D/L)$ and second row $(-IV/144,-U)$. This can also be checked by differentiating on a contour about the first two roots and reducing modulo exact differentials $d(H/\sqrt P)$, with $H=-2VX^2+2UX+IV/36$ and $H=2UX^2-IVX/72-JV/864$ for the two rows. Eliminating the second period gives (4), using $(L')^2-4ID^2=4L(9I(I')^2-(J')^2)$.

If there are $k$ negative components of $D$ and $N$ roots of $R$ in them counted with multiplicity, Rolle applied to $LT'/D$ bounds the critical count by $N+k-1$. In the first component one gains a zero at the left endpoint since $L(0)=0$ and $T'$ is bounded there. This regularity follows by using the analytic local coordinate $\operatorname{sgn}(v)\sqrt{V(m+v)-h_0}$ and integrating the rescaled Taylor series, whose odd terms vanish. One may apply Rolle to any finite list of zeros. Between two successive components there is a root of $R$ by (3), using a multiple zero of $D$ itself if present, otherwise opposite crossing signs. At or after the last right endpoint there is one more root, by (3) and eventual negativity of $R$. Thus at least $k$ positive roots of $R$ lie outside the components. It remains to prove that the total positive count is at most four.

## 3. Polynomial certificate

Expand
$$
 U(t)=d^5 R(t)/13122,\quad
 (dx,dy,dz)=(d+3mM+6ad,\ 27(4ad+M^2),\ 108a).
$$
Here $dx,dy,dz$ denote products. The coefficients are integer polynomials in $(m,a,b)$, of degrees at most $(10,7,7)$. [charts.py](charts.py) constructs them from (2) using symbolic expansion. All chart factors removed below are common monomials. They are nonzero at the physical points assigned to that chart. In particular the leading coefficient of $U$ is a negative constant times $a^2 d^3$.

The following rules certify the bound on parameter boxes. A degree-six real polynomial with at least five positive roots counted with multiplicity would have only real roots. Thus it suffices either to bound the positive count by four or to prove existence of a nonreal root. For the latter purpose an invertible real change of variable, including a translation of energy, is harmless.

### Coefficient enclosures

On each chart use the tensor Bernstein basis on a unit cube in three variables. For a univariate axis of degree $n$, the control value at $j$ for ordinary coefficients $c_k$ is
$\sum_{k\le j}c_k\binom jk/\binom nk$.
A common positive integer clears denominators. The basis is nonnegative with sum one. Thus extrema of the control values enclose every linear functional of the coefficient vector. The code bisects an axis using left rows $2^{-i}\binom ij$ and the reversed matrix on the right, clearing a common $2^n$. Axes cycle in order, starting with axis 0. Except in chart 0, an energy polynomial $P_0(t)=\sum c_jt^j$ is stored in coordinates $X_j=60c_j/\binom6j$.

### Leaf tests

* **v.** Use Descartes. Maximize variations of signs allowed by the coefficient intervals, with zeros omitted. Permitting omissions even at nonzero entries only enlarges the test.
* **v2.** Apply the two half matrices of degree six to $X$. Up to positive factors these give normalized coefficients of $(2+t)^6P_0(t/(2+t))$ and $P_0(1+2t)$. They count roots in $(0,1)$ and $(1,\infty)$. For each possible multiplicity $j=0,\ldots,6$ at 1, add $j$ and omit the last $j$ coefficients on the left and first $j$ on the right. Stop only when a necessary zero is excluded. Every possible sum must be at most four.
* **n, n2, s.** Real-rootedness requires $X_i^2\ge X_{i-1}X_{i+1}$ for $1\le i\le5$. This follows by differentiating $i-1$ times, reversing with formal degree $7-i$, and differentiating $5-i$ times to get a quadratic with nonnegative discriminant. Degree drops are harmless, equivalently use limits of generic real-rooted polynomials. Test for strict violation using interval extrema. The tests use the original polynomial, its half transforms, or a shift by $k/2$ with optional reversal before shifting. All preserve real-rootedness if it holds.
* **d.** Given integers $(a_0,b_0,r_0,d_0)$ with $b_0>r_0>0,\ d_0>0$, expand $60d_0^6P_0((a_0+i b_0+r_0 Z)/d_0)$. For each coefficient bound its modulus above by the largest modulus at any control vector, rounded up by integer square root. For the linear coefficient use a lower bound from a fixed signed real or imaginary component at every vector. If this exceeds the sum of the other upper bounds, Rouché on $|Z|=1$ gives one zero in a disk disjoint from the real line. Approximate roots are used only to suggest disks when generating the certificate.
* **j.** The one special sign identity is specified below.

### Cover

Each chart starts with independent coordinates on $[0,1]$, with any smaller or larger indicated ranges obtained affinely. Overlaps cause no problem. In charts mid and high the third coordinate is mapped to $b\in[-1,1]$.

1. **mid** uses $1/8\le a\le63/64$ and the full $m$ range. **high** uses $63/64\le a\le1$ and $1/8\le m\le1$.
2. Near $(m,a)=(0,1)$ set $s=\max(m,\sqrt{1-a})\le1/8$, with $b$ unrestricted in $[-1,1]$. For **t0** take $(m,1-a)=(s,s^2 q)$ and for **t1** take $(m,1-a)=(s q,s^2)$ with $q\in[0,1]$. In both put $t=1+sT$ and strip the common $s^6$. Here $s>0$. Use only nonreal-root tests.
3. It remains to treat $a\le1/8$. Write $s=1-m>0$, $w=b+m$, so $-s<w<2$. For $w\le0$ and $a\ge s$, chart **8** uses $s=ai,\ w=-sj$, with $a\le1/8$. For $w\le0,\ a\le s$ write $w=-sv$. When $a\le sv^2/4$ use **0** with $a=s q v^2$ and $q\le1/4$. Otherwise put $a=s q^2,\ w=-s q j,\ 0\le j\le2$. Either $s\le1/2$ (**10**) or $q\le1/2$ (**11**), since $a\le1/8$.
4. For $w\ge1$ use **5** with $1\le w\le2,\ a\le1/8$. For $0\le w\le1$ split by a largest entry among $a,w,s$. If $a$ is largest, chart **4** uses $s=ai,\ w=aj,\ a\le1/8$. If $w$ is largest, put $s=wi,\ a=wq$. Then $q\le1/2$ (**31**) or $w\le1/4$ (**32**).
5. If $s$ is largest put $w=sv$. When $a\le sv^2$ put $a=s q v^2$. At least one of $s\le1/2$, $q\le1/2$, $v\le3/4$ holds (**60**, **61**, **62**) since otherwise $a>9/64$. In the remaining case put $a=s q^2,\ w=s q j$ with $j\le1$. Either $s\le1/2$ (**70**) or $q\le1/2$ (**71**).

In parts 3–5 the plain substitutions affect only parameters. The routine trim removes the lowest common powers on those axes. In particular $w=0$ can be assigned to **8**, **10** or **11** without dividing by $w$.

### Special test in chart 0

After stripping common powers write the seven coefficients in ascending order as $(s^2 A,sB,C,D_0,E,F_0,G)$, with $G<0$. Here $s,q,v$ are the actual coordinates before any rescaling to the unit cube. The test uses
$$
 h=8+64q-32qv+32q^2v^2,\qquad
 \ell=-120q^3v^4+180q^2v^3-328q^2v^2-90qv^2+176qv-112q+15v-6 .
$$
Set $K=h+s\ell$ and $J_0=[h((2C-B)/s-3D_0)-\ell B]/s$. The script checks divisibility before either division. It follows that
$$
 2hC=KB+3shD_0+s^2J_0 .
$$
On a box with $F_0\le0,\ K\ge0,\ J_0\le0$, five variations would require $A>0,B<0,C>0,D_0<0,E>0$. This contradicts the identity since $h>0$. The ordinary variation test on this chart uses $(A,B,C,D_0,E,F_0,G)$, preserving signs for $s>0$.

## 4. Reproduction and conclusion

Run [check.py](check.py) with the option **--replay** in the directory containing [charts.py](charts.py) and the [17 certificate trees](trees). Each file lists ordered tree nodes in preorder. A plus means subdivision into both closed halves. Any other entry requires the specified leaf check to pass. The verifier checks exhaustion of each list. It uses exact integers and rational numbers throughout replay. [Output](check.txt) records 7,438 internal nodes and 7,455 leaves. The leaf counts are 570 v, 3,035 v2, 538 n, 462 n2, 2,183 s, 664 d and 3 j. These checks cover the whole box (1). Therefore $R$ has at most four positive roots with multiplicity, and §2 proves the theorem.
