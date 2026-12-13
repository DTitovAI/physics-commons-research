# 5. A visible beat at fixed time and an observation lower bound

The test uses adjacent fast bands. It cannot be reduced to a calculation with all vertical frequencies divisible by $N$. The argument adapts the covariance-preserving design of [issue 673, Section 5](https://github.com/DTitovAI/physics-commons-research/blob/fb454aba7d9e54ed5ce84f8011ab86e411d78556/pc-714-vertical-feedback/design.md) to the new pressure projection and the moving frame.

## A fixed-time consequence for the initial example

Use $m=(1,1,-1)$, $e=(1,1,2)$, and the two-wave data of [Section 1](frame.md). The first harmonic in vertical velocity satisfies, for small fixed $T>0$ and $0\le t\le T$,
$$
 2\langle u_3(t),\sin(m\cdot X)\rangle
   =\delta\,t/3 + O(\delta\,t^{3/2}+e^{-cN}),\qquad 0\le\delta\le1 . \tag{16}
$$
All constants are independent of $N,\delta$. The shrinking-time comparison in [the initial diagnostic](beat.md) alone did not give this.

In fact on $[0,t]$ use (6)–(7) with the time length set to $t$. They give $\|q\|_X=O(t)$ and $\|V-V_{\rm lin}\|_X=O(\sqrt t)$ for bounded complex $\delta$, say $|\delta|\le2$, where $V_{\rm lin}$ is free heat flow. The Picard iterates on the shorter interval agree term by term with the restrictions of the original iterates. Their limits therefore agree as well. In (5), replacing the two factors by free heat solutions therefore costs $O(t^{3/2})$ at the one tested mode. At $\delta=0$ there is a single shear with zero self-advection and zero slope, so this error vanishes. Cauchy's integral formula applied in $\delta$ makes it $O(\delta\,t^{3/2})$. The linear products give sine coefficient
$$
 \frac{\delta}{3}e^{-3\nu t}
   \int_0^t e^{-\nu(2N^2+2N)s}\,ds
   =\delta\,t/3+O(\delta\,t^2)
$$
for the vertical component, by the projection computation of Section 1. Now apply the physical estimate (11). For a sufficiently small fixed positive time and $\delta=N^{-1/4}$ the physical coefficient is at least $\delta t/6$ for large $N$. Thus one knows which large wave survives. This statement concerns the actual velocity, not a difference of forecasts.

## Uniform information bound

Fix $B>0$, a positive $t_*\le T(B)$ and sufficiently large $N$. For expected energy of the pair $\pm m$ at $t_*$ the optimal worst-case absolute error with $D$ real linear readings satisfies
$$
 c_{B,t_*}D^{-2}-C_Be^{-c_B N}
 \ \le\ \mathcal R_D\ \le\
 C_B(D^{-2}+e^{-c_BN}). \tag{17}
$$
One may decrease $c_B$ to combine exponential terms. In particular the orders match for $D$ growing polynomially in $N$, or up to $e^{c_BN/4}$ for sufficiently large $N$. This is not a fixed-$N$ asymptotic as $D\to\infty$. Upper information is specified in [Section 4](observation.md). The lower estimate holds even if each new deterministic linear reading can be chosen using the exact joint law of all preceding readings, with the whole initial covariance announced for free. This is not sample-by-sample adaptivity. The lower bound uses general laws, without a homogeneity constraint.

Take $d=4D$ and $\ell\in I=\{D+1,\ldots,5D\}$. Use the waves
$$
 L=e\sin(m\cdot X),\quad A_\ell=e_2\cos(x+N\ell z),\quad
 B_\ell=e_1\cos(y-(N\ell+1)z).
$$
The letter $L$ here denotes a wave only. For a fair sign $r$ and real coefficient vectors $c,w$ with $\|c\|_2\le1,\ \|w\|_2\le2$, use initial field
$$
 u_0=a\left(rL+\sum_\ell(c_\ell A_\ell+w_\ell B_\ell)\right).
$$
These fields are solenoidal. The slow labels lie in a fixed finite set, the fast amplitudes meet at most four dyadic blocks, and (1) is bounded by $C|a|$ independently of $N,D$. The fields have no initial remainder. The high labels of the $B_\ell$ family include the nonzero vertical offset $-1$.

In the moving profile the sine at $m$ has order-one-in-$a$ coefficient $ar e^{-3\nu t}e$. Its quadratic term from (5) is
$$
 \frac{a^2}{6} e\,e^{-3\nu t}\sum_\ell c_\ell w_\ell I_\ell(t),
 \qquad I_\ell(t)=\int_0^t e^{-2\kappa(\ell^2+\ell/N)s}\,ds .
$$
Indeed equal fast indices in the two families are required by the angle average, the projected cross coefficient is $e/6$ as in (16), and the shear by itself has zero self-advection. The energy of the pair in physical space is
$$
 \frac{3a^2}{2}e^{-6\nu t}
 +\frac{a^3r}{2}e^{-6\nu t}\sum_\ell c_\ell w_\ell I_\ell(t)
 + O_B(a^4D^{-2}+e^{-c_BN}). \tag{18}
$$
To justify the **uniform** remainder apply (13)–(15) in a fixed complex disk $|a|\le a_0(B)$ to compare the profile with the low shear alone. The difference in means is $O_B(D^{-2})$ there since every changed block has $r_{\rm block}\gtrsim D$. So is the bilinear energy difference using opposite indices. Cauchy's estimate for orders at least four gives $O_B(a^4 D^{-2})$ on $|a|\le a_0/2$. Apply (11) only after returning to real inputs. The energy of a real sine of vector amplitude $v$ in the pair convention is $|v|^2/4$.

To construct the two laws run the observer first with $r,c,v$ independent, $c,v$ each uniform on the $2d$ signed coordinate unit vectors, and $w=v$. Take the kernel projector $P$ of the $D$ chosen readings restricted to the $B_\ell$ family, so $\operatorname{tr}P\ge3D$. Put $Q=I-P$. Keep $r,c$ and replace $w$ by
$$
 w_\pm=Qv\pm r P c.
$$
The length is at most $\sqrt2$. Both experiments preserve the reference mean and all two-position covariances since $\mathbb E w_\pm w_\pm^\top=I/d$ and all mixed second moments between the three families vanish. Every chosen reading agrees pathwise with its reference value, because $w_\pm-v$ belongs to the kernel. Induction gives identical observation histories.

In (18) the expected signed sum is $\pm d^{-1}\sum_\ell P_{\ell\ell}I_\ell(t_*)$. Its magnitude is at least $(3/4)\min_{\ell\in I}I_\ell(t_*)\gtrsim_{t_*}D^{-2}$, by $1\le\kappa\le4$. Choose $a>0$ sufficiently small depending on $B,t_*$ so that the fourth-order remainder is dominated. Half the difference between the two answers gives (17). This lower bound also applies to the low spectrum in sum norm. For an observer limited to individual Fourier coordinates, one may instead choose a single missed pair of high waves and randomize the spatial origin for homogeneous laws. In this last variant take a fixed list of coordinates, miss both high families at a common $\ell$, and compare two opposite relative signs against the same low sine. Translation preserves pair energy and kills all off-diagonal covariances.
