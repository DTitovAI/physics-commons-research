# 7. Why order square root of N spatial measurements are necessary

The argument uses the sign and projection construction from [Section 5](sharp.md), now with a **fast** reference wave. An undetected slow velocity of order $1/N$ moves this wave by a nonvanishing fraction of a cycle. Only the initial covariance and the observed joint law are shared. This is a different example from the degree obstruction in [Section 6](centering.md).

Let $d=\lfloor\sqrt N\rfloor$ and take the $d$ positive integers $d+1,\ldots,2d$ as the fast block $I$. Take $D\le d/4$. Use the same $A_\ell,B_\ell,m,e$ as in Section 5, but start with
$$
 a\left(e_2\cos(Nz)+\sum_{\ell\in I}(c_\ell A_\ell+w_\ell B_\ell)\right).
$$
The amplitude $a>0$ will be fixed independently of $N$. The coefficient vectors have lengths at most two. These are zero-mean smooth fields, bounded in (1) by a fixed multiple of $a$. For large $N$ the reference carrier is separated from every hidden index.

## Expansion of the accumulated phase

The solution with only the reference carrier is
$V_{\rm ref}=a e^{-\kappa t}e_2\cos\theta$, $F_{\rm ref}=0$. Apply (13), (15) and (2) on a fixed complex disk $|a|\le a_0(B)$ to the data with and without the hidden block. This gives uniformly
$$
 \|V-V_{\rm ref}\|_Y+\sup_t\|F(t)\|_\infty\le C_B/d^2.
$$
In particular, Cauchy's formula bounds the sum of terms of degree at least three in $F$ by $C_B a^3/d^2$ on the smaller real disk. Initially there is no slow mode. Thus $M_1=q_1=0$ in degree one. By (5) the only nonzero quadratic terms in the mean come from the paired hidden families at equal $\ell$ as in Section 5. The carrier alone and each family alone are shears. The carrier cannot interact with a hidden wave to create a mean because their angular frequencies differ. Since $e_3\cdot e/6=1/3$, (2) now gives
$$
 NF(X,t)=a^2 Z(t)\sin(m\cdot X)+O_B(a^3),\quad
 Z(t)=\sum_{\ell\in I} b_\ell(t)c_\ell w_\ell,\quad
 b_\ell(t)=\frac{N}{3}\int_0^t e^{-3\nu s} I_\ell(s)\,ds. \tag{23}
$$
Here $I_\ell$ is defined in Section 5. The $b_\ell$ are bounded above on $[0,T]$ and bounded below by $b_*>0$ on $[T/2,T]$, independently of $N$ for large $N$. Indeed $\ell^2\asymp N$, and restricting the outer integral to $[T/4,T/2]$ suffices for the lower bound. In particular $|Z|\le C_T$.

Use (11) and evaluate the profile difference at the **same** real phase $F$. It costs $O_B(d^{-2}+e^{-c_BN})$ in integrated $L^2_X$. Thus one may replace the physical second velocity component, when computing the spatially averaged variance integrated over $[T/2,T]$, by the real scalar
$$
 H=a e^{-\kappa t}\cos(Nz-NF).
$$
Both velocities have bounded $L^\infty_t L^2_X$ norms. The change to the integrated variance is $O_B(d^{-2}+e^{-c_BN})$. Pointwise
$$
 H=a e^{-\kappa t}\cos(Nz)+a^3 e^{-\kappa t} Z(t)\sin(m\cdot X)\sin(Nz)+O_B(a^4).
$$
The first term is deterministic. Subtracting the mean before squaring therefore gives
$$
 \int_{\mathbb T^3}\operatorname{Var}(H)\,dX
    =\tfrac14 a^6 e^{-2\kappa t}\operatorname{Var}(Z(t))+O_B(a^7). \tag{24}
$$
The factor $1/4$ is exact because $m$ and $Ne_3$ are independent spatial frequencies. It is important here that the physical replacement error is used **after integration in time**, without asserting a pointwise-in-time tail bound.

## Two laws indistinguishable even by sequential probes with a covariance oracle

Let $c,v$ independently be uniform on the signed unit coordinate vectors in dimension $d$. On the first law take $w=v$. Record the $D$ readings chosen by the deterministic procedure using the entire initial mean and covariance and the previous joint reading laws. Let $P$ be the orthogonal projector onto their common kernel restricted to the family $B_\ell$, of rank at least $3d/4$, and $Q=I-P$.

On the second law take $w=Qv+s P c$ with $s$ an independent fair sign. Then $\|w\|_2\le\sqrt2$, $\mathbb Eww^\top=I/d$, $\mathbb Ecw^\top=0$ and $\mathbb Ew=0$. The joint initial first and second moments in physical space are unchanged. The reading histories are identical by the same kernel induction as in Section 5.

Both $Z$ have zero mean. On the first law $\mathbb EZ^2=\sum b_\ell^2/d^2=O(1/d)$. On the second, conditioning on $c$ and using the fair sign gives
$$
 \mathbb EZ^2\ge\frac1d\sum_\ell b_\ell^2 P_{\ell\ell}^2
 \ge b_*^2\left(\frac{\operatorname{tr}P}{d}\right)^2
 \ge 9b_*^2/16
$$
on $[T/2,T]$. In (24) first fix a sufficiently small positive $a$ so the seventh-order bound cannot cancel the leading gap. Then take $N$ sufficiently large that the integrated replacement error and the $1/d$ term are negligible. This separates the two integrated stresses by a fixed positive amount. Any single forecast must err by at least half that amount on one of the two laws. This proves the spatial necessity in (19), even with exact joint reading laws and the initial covariance.

This proof concerns an ensemble selection of weak solutions for each finite set of smooth initial data. Every choice satisfies the estimates. No assumption about unique solutions for arbitrary fixed three-dimensional data is used.
