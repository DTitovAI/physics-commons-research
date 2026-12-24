# III. Averaging before estimating the curvature

We prove [Theorem A](proof.md) at $S=\beta^{2/7}$ in lattice units. Write $R=\sqrt S$. Work on the lift to $\mathbb Z^4$. All underlying variables come from the periodic field. A gauge used on the lift need not be periodic.

## 1. The error in replacing the evolution by ordinary heat

At time zero choose a frame at each site $z$ by transport from the origin in coordinate order. Keep that gauge change fixed through time $S$. Sliding one last edge back through the later coordinate segments uses at most $|z|_1$ elementary squares and cancellations. By (6) of [II](2-initial.md) and unitary invariance this bounds $\|U_i(0,z)-1\|_4$ by $C(1+|z|_1)/\sqrt\beta$. Integrating (8) gives
$$
 \|U_i(s,z)-1\|_4\le C(1+|z|_1+\sqrt s)/\sqrt\beta. \tag{10}
$$
Norms of covariant quantities are unchanged by this random time-independent gauge. We only use stationarity for those norms.

For an axis $j>0$ write $V(z)=\mathrm{Ad}_{U_j(z)}$ and $c(z)=(V(z)-I)Q(z+j)$ for any plane component. The contribution of that axis to $(\Delta_A-\Delta)Q(z)$ is exactly
$$
 c(z)-c(z-j)+(I-V(z-j)^{-1})D_j Q(z-j).
$$
Indeed the last term contributes $c(z-j)+(V(z-j)^{-1}-I)Q(z-j)$. Put $w_s(z)=1+|z|_1+\sqrt s$. The norms in $L^2$ of $c$ and of the last term are respectively bounded by $Cw_s(z)/\beta$ and $Cw_s(z)/(\beta\sqrt{1+s})$, by (6), (8), (10). The remaining term $LQ$ has norm at most $C/\beta$ by I and (6).

Let $p_v$ be the heat kernel on the line for jumps of rate one in each direction, $P_v$ the fourfold product. By Fourier inversion $p_v(0)\le C/(1+\sqrt v)$, using the multiplier $\exp(-2v(1-\cos\theta))$. The variance is $2v$. The kernel is symmetric decreasing on nonnegative integers. Indeed its forward drops $p_v(l)-p_v(l+1)$ obey heat for $l>0$ and at 0 have derivative equal to the drop at 1 minus three times the drop at 0. The system preserves nonnegativity by its bounded generator with nonnegative off-diagonal entries. Telescoping gives
$$
 \sum_z|\delta_j P_v(z)|\le C/(1+\sqrt v),\qquad
 \sum_z |z|_1 |\delta_j P_v(z)|\le C
$$
for either unit ordinary difference. In the differentiated coordinate use the weighted telescoping sum, and in the others use the second moment.

Duhamel with ordinary heat at the origin and summation by parts on the divergence therefore give
$$
 \|Q(S,0)-P_S Q(0,\cdot)(0)\|_2
 \le\frac C\beta\int_0^S
 \left(1+\frac{1+\sqrt s}{1+\sqrt{S-s}}
 +\frac{1+\sqrt{S-s}+\sqrt s}{\sqrt{1+s}}\right)\,ds
 \le CS/\beta. \tag{11}
$$
Here the first argument of $Q$ is time. All lift sums converge by the heat moments. In particular we pay for one differentiated kernel or one differentiated field, avoiding a factor $R$ in the accumulated error.

## 2. Initial heat average via two paths

In each of the two coordinates of the plane use the mixture of uniform intervals $[-l,l]$, with weights $(2l+1)(p_S(l)-p_S(l+1))$, $l\ge0$. These give exactly $p_S$ by telescoping. For the resulting length $m=2l+1$,
$$
 \mathbb E_{\rm mix} m^{-1}=p_S(0),\qquad
 \mathbb E_{\rm mix}m^2=1+24 S
$$
by the conditional second moment $(m^2-1)/12$. Use independent lengths $m,n$, and ordinary heat weights for the transverse offset $z$.

Fix such a rectangle of **bases**. Orient its sides in the signed plane directions of $Q$. Choose the initial corner so that a forward sweep visits those bases, including for negative directions. Compare the two monotone boundary paths between opposite corners. Interchange adjacent perpendicular steps, maintaining the same sense of interchange, so that each of the $mn$ plaquettes occurs exactly once. The difference of the two transports equals
$$
 \sum_p A_p Q_p B_p .
$$
Indeed a corner difference is $(H_{ij}-1)$ times the reversed-order corner product. Prefixes and suffixes including this corner are unit quaternion products of length at most $m+n$. This identity remains true on the lift when some projected cells repeat.

In the chosen frame, (10) at zero bounds the $L^4$ distances of $A_p,B_p$ from 1 by $C(m+n)(1+m+n+|z|_1)/\sqrt\beta$. By (6) the $L^2$ error per term on replacing $A_p Q_p B_p$ by $Q_p$ is at most $C(1+m+n+|z|_1)^2/\beta$. The norm of the path difference itself is bounded by (9). Divide by $mn$ and average the bounds. Independence and $\mathbb E_{\rm mix} m^{-1/2}\le\sqrt{p_S(0)}$ give
$$
 \|P_S Q(0,\cdot)(0)\|_2
 \le C\left(\beta^{-1/2} R^{-3/2}+R^2/\beta\right). \tag{12}
$$
At $R=\beta^{1/7}$ both terms are $O(\beta^{-5/7})$, as is (11). Squaring and summing the six positive plaquette types proves (A) at $S$. Translation invariance here is for the original norms. Total energy decreases sample by sample, so (A) follows at every later time.

## 3. Consequences for moving observation scales

Set $B=\beta^{5/14}$, so the resulting energy density bound is $C B^{-4}$. We spell out the use of [Yu #4736, (2), (19), §§6 and 7.4](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-D11/proof.md). Take $s_N\ge 2B^2$, $0\le v\le V$ and look at time $s_N+B^2v$. Rescale lengths by $1/B$. Use a fixed rectifiable closed curve of length $\ell$ in the lifted rescaled space, path lengths at most $M$ in those units, and a uniform parametrized error at most $\delta$. Put $d=\delta+1/B$.

For a small fixed $r>0$ take cubes of integer radius $q=\lfloor rB\rfloor$. In (19) start at $S$, without truncation. The expected total dissipation after $S$ is at most $\mathbb E E(S)$. The argument of (19) thus uses $K=C N^4 B^{-4}$ and bounds the expected maximum box energy from $s_N-q^2$ to $s_N+B^2V$ by $C(r^4+\sqrt V r^3)$. The start exceeds $S$ for all sufficiently large $\beta$. Cover the curve by $O(1+\ell/r)$ centers. Except on an event of probability at most $C(1+\ell)(r^3+\sqrt V r^2)$ all these boxes stay below the small energy threshold. By Yu's (2) this bounds plaquette chords by $C/q^2$ and forces by $C/q^3$ on an inner tube throughout the window.

For $d$ sufficiently small compared to $r$, the ribbon count of §6.1 uses $O(B^2(d^2+Md))$ squares inside this tube. Telescoping the time derivative on at most $MB$ links gives the simultaneous bound
$$
 |W(c,v)-W(c',v')|\le C(1+M)
 \left(d/r^2+|v-v'|/r^3\right),
$$
where the time arguments abbreviate the indicated lattice times. The torus side $N/B$ tends to infinity. First choosing $r$ small gives tightness in continuous time on each fixed $[0,V]$, and then $d\to0$ gives simultaneous approximation independence in probability at equal times. For one deterministic loop of $k=o(B)$ steps, sort its lifted word by at most $k^2$ swaps. Translation invariance and (A) bound the expected trace defect at any time after $S$ by $C k^2 B^{-2}$. Neither assertion gives convergence on a fixed physical circle.

[IV. Local regularity](4-regularity.md)
