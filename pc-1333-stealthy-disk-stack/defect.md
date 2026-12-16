# A single shifted row detects the closed orders

Use [the exact transfer](transfer.md) and its notation. Let $o$ denote the all-zero stack, $w$ the stack differing only by bit 1 at cell zero. Write $A_0=A(o)$ for the normalized periodic matrix, and
$$
 L=H^s_{w,o}H^u_{o,w}
   =\lim_{n\to\infty} A_0^{-n} A_w(n,-n) A_0^{-n}.            \tag{6}
$$
All matrices in (6) are in the same real coordinates at the chosen parameters. Both halves of the loop have convergent holonomies by eventual agreement. We will exclude a common invariant probability on projective directions.

## 1. The reference cell

At $k=0$ all transfers are the identity in the scaled variables. Let $G=\partial_k A_0(0,d)$. At first order in $k$ use constant $Z$ in (3) of the transfer proof, and integrate over the cell. The term linear in $d$ uses just the order-zero disk fraction. After determinant normalization,
$$
 G=h\begin{pmatrix}
 0 & 1-d f\\
 s^2-1+d s^2 f& 0
 \end{pmatrix}+O(d^2).                                      \tag{7}
$$
All first-order entries before determinant normalization in this formula have zero trace as well. Since $\det G=h^2(1-s^2-d f)+O(d^2)$, it is uniformly positive on $|s|\le1$ at sufficiently small fixed negative $d$. From $\det A_0=1$,
$$
 \operatorname{tr} A_0=2-\det(A_0-I)
             =2-k^2\det G+O(k^3).
$$
For all sufficiently small $k>0$, uniformly in $s$, $0<\operatorname{tr}A_0<2$. It is elliptic with no invariant real line or two-element set of real lines. A swap of two lines would require trace zero.

## 2. The coefficient in the loop

At $k=0$ differentiation of a finite product adds the derivatives of its factors. Uniform convergence on a complex neighborhood in (6) justifies passing derivatives to the limit. It follows that
$$
 \partial_k L(0,d)
  =\sum_{n\in\mathbb Z}
   \left(\partial_k A(\sigma^n w)(0,d)-\partial_k A(o)(0,d)\right), \tag{8}
$$
where $\sigma$ is the shift. The sum is absolutely convergent by (4) of the transfer proof and Cauchy estimates, uniformly on a small complex $d$ disk. The coefficient of $d$ cancels since the two row placements have identical horizontal means at every height. At order $d^2$, before subtracting half the trace, integrate
$$
                  B_s\chi\mathcal K\chi E Z                    \tag{9}
$$
over the output heights of the whole line and take the difference of stacks. Here $Z$ is constant. There is no first-order change in $Z$ to include because (8) is the derivative at $k=0$, and the right side of the centre equation already contains the factor $k$.

At $k=0$ put $\kappa=2\pi |m|/a$ for $m\ne0$. In a row with offset zero the horizontal harmonic at height $t$ relative to the disk centre is
$$
 b_m(t)=a^{-1}\int_{x^2+t^2<r^2} e^{-2\pi i m x/a}\,dx .
$$
It is real, even in both $m$ and $t$. The translated row multiplies it by $(-1)^m$. The order-zero term in (9) is unchanged. Terms using two points of the same row also agree, including the contact term, since the two phases multiply to one. Only pairs with exactly one row equal to zero and **odd** intermediate order survive. Their phase difference is $-2$. The off-diagonal entries of $\mathcal K_m$ are odd in $m$ at $k=0$, so cancel between opposite orders. The two diagonal kernels for different rows are
$$
 +\tfrac{\kappa}{2} e^{-\kappa|y-y'|},\qquad
 -\tfrac{\kappa}{2} e^{-\kappa|y-y'|}.
$$
With the two signs of $B_s$ and $E Z=(b,s v)$ in order zero, the resulting coefficient acts on $(v,b)$ by positive multiples of $(b,s^2 v)$.

For an ordered pair of row centres separated by $jh$, $j\ge1$, the double integral of the exponential with its two harmonics is
$$
 e^{-\kappa jh}\left(\int b_m(t)e^{\kappa t}dt\right)^2
 =e^{-\kappa jh}(\pi r^2/a)^2 .                              \tag{10}
$$
Indeed the disks do not overlap vertically, and the complex exponential inside the disk integral is harmonic with value one at the centre. The disk mean value identity is exact. All separated integrals are absolutely summable before cancellations, by the distance $h-2r>0$. Same-row terms can first be paired via translation of the row, or by Fourier truncation and boundedness of the closed-order operator.

There are two signs of $m$, two choices of vertical side, and two orders of the distinct rows. The factor two from the phase difference cancels the half in each kernel. Thus
$$
 \partial_k L(0,d)=d^2 c
       \begin{pmatrix}0&1\\s^2&0\end{pmatrix}+O(d^3),\qquad
 c=8(\pi r^2/a)^2\sum_{\substack{m\ge1\\m\ {\rm odd}}}
           \frac{2\pi m/a}{\exp(2\pi m h/a)-1}>0 .              \tag{11}
$$
The leading matrix is traceless, so determinant normalization does not affect it. The error estimate follows from the analytic bounds for (8), without comparing a finite contrast expansion over a diverging length.

## 3. All crossing angles and all small positive frequencies

For the ordinary matrix commutator the preceding formulas give
$$
 (A_0 L-L A_0)_{11}=k^2(h c\,d^2+O(|d|^3))+O(k^3).             \tag{12}
$$
The angular cancellation in the coefficient is $s^2-(s^2-1)=1$. Choose negative $d$ small first and then $k$ small depending on $d$. The coefficient $h c$ has positive minimum on the compact aspect interval. In particular the matrices do not commute anywhere in the parameter range after shrinking it.

Suppose a probability on the real projective line were invariant under both matrices. Any atom of maximal mass has a finite orbit under the generated group, and all projective masses are strictly below one since $A_0$ has no invariant line. If the group is unbounded, take group elements of diverging norm and divide by their norms, passing to a rank-one limit. Outside its kernel line the images converge to the image line. Invariance forces an atom of mass at least $1-m$ on that image line, with $m$ the maximal atom mass (zero for a diffuse measure). Thus $m\ge1/2$, yielding an invariant set of one or two maximal atoms, impossible. If bounded, the closure is a compact subgroup of $SL(2,\mathbb R)$. Averaging a positive definite form conjugates it into $SO(2)$, contradicting (12). There is therefore no common invariant probability, without any irrationality restriction on the ellipse angle.
