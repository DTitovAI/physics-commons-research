# A two-scale modulus for rank-two spin pairs with unknown analyzing powers

Denis Titov · Independent researcher · Physics Commons PC-90344

## 1. Claim and notation

Use the experiment of [PC-90344](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90344) and the notation of [Zhang and Cui, §§2–5,9](https://github.com/DelicateNorman/spin-pair-calibration/blob/1635d6d18bb1bda708b7c5f84b0112492f095ced/proof.md) (ZC). The state of two qubits has trace one and rank at most two. Its Pauli coordinates are $a,b,T$. The two powers $\alpha,\beta$ lie in $[1/3,2/3]$. Put $u=\alpha\beta$ and $(A,B,D)=(\alpha a,\beta b,uT)$. For a pair of parameters use a prime to distinguish the second one. Let $e$ be Euclidean distance between the observed triples, including the Frobenius norm for $D$, and $d$ Euclidean distance between the power pairs. For concurrence let $F=|C-C'|$ and $C_*=\max(C,C')$.

**Theorem.** Uniformly over this whole set,
$$
 F\lesssim e^{2/3}+\sqrt{e\sqrt d}.                                     \tag{1}
$$
Consequently for the stated absolute loss,
$$
 R_{n,m}\lesssim n^{-1/3}+n^{-1/4}(1+m)^{-1/8}
$$
for all positive integers $n$ and nonnegative integers $m$. Constants are absolute. The proof of the upper bound does not require the proposed converse.

Two ingredients are particularly useful. Away from two pure marginals a positive rank-one addition replaces an indefinite subtraction. Near two pure marginals, work with $u\rho$ in local eigenframes. Its off-diagonal entries are observed to order $e$. A rank-one Schur complement gives three complex products. Comparing one redundant product controls a perturbation of a spin-flip gap even when individual factors cannot be estimated accurately.

## 2. Preliminary facts and the region with a mixed marginal

Let $\rho=XX^*$ with two columns and $J=\sigma_y\otimes\sigma_y$. The singular values of $X^t JX$ are the spin-flip roots by cycling rectangular products. Denote their sum by $L$ and their difference by $C$. A zero column is allowed. The same formulas for a nonnegative scalar multiple of the state multiply both values by that scalar.

We use the following facts proved in ZC, Lemmas 1–2 and Theorems 1–2,
$$
 FC_*\lesssim e,\qquad F\lesssim(e+d)^{2/3}.                             \tag{2}
$$
For clarity, the first follows by ordering $u'\ge u$, setting $s=u^2L^2,k=u^2C^2$, $G=D-AB^t$, and using the two highest eigenvalues $s,k$ of both $DD^t-\beta^2 AA^t$ and $D^tD-\alpha^2BB^t$. At least one subtracted power increases weakly, so $s'\le s+O(e), k'\le k+O(e)$. The identities $-\det G=sk/u$ and $\|G\|\le\sqrt s$ give $sk\le(u/u')s'k'+O(e\max(s,s'))$ by column expansion. For $s>e$, this yields $k\le (u/u')k'+O(e)$. For $s\le e$, both are $O(e)$. Thus $|k-k'|+k'|1-u/u'|=O(e)$, giving the first assertion. For the second, inversion costs $O(e+d)$ in state norm. At state discrepancy $\epsilon$, if both second eigenvalues are at most $\epsilon^{2/3}$, the leading Gram columns agree to $O(\epsilon)$ up to phase, and the gap differs from the modulus of the leading spin-flip diagonal by at most the second eigenvalue. Otherwise the two positive matrix square roots differ by $O(\epsilon/\sqrt{\epsilon^{2/3}})$ in Frobenius norm by division in mixed eigenbases. Apply singular-value perturbation to their spin flips. This is the gap-independent argument of ZC §5.

We need one more representation. Set $H=T-ab^t$, $h=1-|a|^2$. When $h>0$ the first two singular values of
$$
                   (I-aa^t)^{-1/2}H
$$
are $L,C$. Here and below the inverse square root acts on the real three-dimensional coefficient space. To see this, take the first spin axis along $a=(0,0,r)$ by a proper rotation. Use a diagonal filter on that qubit with entries $((1-r)/(1+r))^{1/4}$ and its inverse, in this order. The filter has determinant one, so it preserves $X^t J X$ without normalization. For the filtered, unnormalized state the trace is $\sqrt h$, the first polarization vanishes and the correlation rows become $T_{1:},T_{2:},(T_{3:}-r b^t)/\sqrt h$. This follows by applying the diagonal matrix to $I,\sigma_z$ and observing that the other Pauli matrices are unchanged under this congruence. These rows are exactly the displayed matrix in the chosen axes. ZC Lemma 1 on the filtered state gives the claim, since that lemma is homogeneous upon rescaling all Pauli coefficients and spin-flip roots by the trace. No lower spectral gap is needed.

In observed coordinates this gives the second singular value $u C$ of
$$
                  (I-AA^t/\alpha^2)^{-1/2}G.                         \tag{3}
$$
Where $h$ stays bounded below, changing the data costs $O(e)$ by smoothness. At fixed data changing the power amounts to invertible left multiplication within $O(d)$ of identity. This changes a singular value by at most a relative $O(d)$ by min-max. Hence $F\lesssim e+d C_*$ there, and likewise with the parties reversed. Multiplication by $F$ and (2) suffice for (1) on any such region.

## 3. Reduction to one product corner

Suppose (1) fails along a sequence with its ratio tending to infinity. By (2) we may take $e>0,\ e\to0,\ d\to0,\ e=o(d)$. Extract convergent subsequences. In view of (3) both marginal lengths must tend to one. The limit is a pure product, since a state with a pure marginal is supported in the corresponding one-dimensional factor. From now on all estimates are along this sequence with fixed comparison constants. This compactness argument yields a universal bound without a numerical value for its constant.

Align each marginal with positive $z$ separately at each point. Choose smooth local rotation frames in neighborhoods of the limiting directions. The respective rotations at the two points are $O(e)$ apart because they are functions of $A/|A|,B/|B|$. Thus in the new frames the observed tensors still differ by $O(e)$. Local rotations preserve concurrence. In the order $00,01,10,11$ write
$$
 u\rho=\begin{pmatrix}
 T_0&\bar h_1&\bar h_2&\bar g\\
 h_1&b_1&f&-\bar h_2\\
 h_2&\bar f&b_2&-\bar h_1\\
 g&-h_2&-h_1&b_3
 \end{pmatrix}.                                                     \tag{4}
$$
The signs and conjugations follow from diagonal partial traces. The local Pauli terms and identity are diagonal. Therefore every off-diagonal entry differs by $O(e)$ because its contribution comes entirely from $D$. Here $T_0$ stays bounded below, and $b_i,h_i,g,f=o(1)$. Use $\Delta$ for an endpoint difference, and a subscript $*$ for the larger absolute value. We have $|\Delta T_0|=O(d)$ and
$$
 4b_3=(\alpha-|A|)(\beta-|B|)+D_{zz}-|A||B|,
$$
so $\Delta b_3=o(d)$. Also $2(b_2+b_3)=\beta(\alpha-|A|)$ and $2(b_1+b_3)=\alpha(\beta-|B|)$. Relabel the parties along a subsequence so $|\Delta\alpha|\ge d/\sqrt2$. Then $|\Delta b_2|\asymp d$, $|\Delta b_1|=O(d)$.

The Schur complement of $T_0$ is positive of rank at most one. Write it as $(U,V,W)^t(\bar U,\bar V,\bar W)$, with $V$ real nonnegative. Put
$$
 P=U\bar V=f-h_1\bar h_2/T_0,\quad
 Q=W\bar V=-h_1-g\bar h_2/T_0,\quad
 S=W\bar U=-h_2-g\bar h_1/T_0.                                      \tag{5}
$$
No convention on the remaining phase when $V=0$ is needed. The diagonal equations immediately give
$$
 |\Delta V^2|\asymp d,\quad |\Delta |U|^2|=O(d),\quad
 |\Delta |W|^2|=o(d).                                               \tag{6}
$$
In fact the squared off-diagonal corrections divided by $T_0$ all have differences $o(d)$.

Write $v=V_*,\ b=U_*,\ w=W_*,\ G_0=g_*,\ M=P_*$. In particular $v^2\gtrsim d$. The crude bounds $|\Delta P|+|\Delta Q|=o(d)$ already imply
$$
                        b=O(v),\qquad w=o(v).                       \tag{7}
$$
Indeed subtract the identities $|P|^2=V^2|U|^2$ starting at the endpoint of larger $|U|$. Then $d b^2\lesssim d v^2+vb\,o(d)$. Using $|Q|^2=V^2|W|^2$ from the endpoint of larger $|W|$ gives $d w^2\lesssim v^2 o(d)+vw\,o(d)$. These comparisons use no lower bound on the smaller $V$.

## 4. The redundant product

By (5), $|h_1|\le |V||W|+O(|g||h_2|)$ and $|h_2|\le |U||W|+O(|g||h_1|)$. Absorbing the terms quadratic in $g$ and using (7) gives
$$
 |h_i|\lesssim v w,\qquad |h_1 h_2|\lesssim w^2(M+G_0 v^2).
$$
The second bound follows by multiplying the two pointwise estimates, since $|UV|=|P|$. Returning to (5) and using (4) therefore gives
$$
 |\Delta P|\lesssim e+d w^2(M+G_0 v^2),\qquad
 |\Delta Q|+|\Delta S|\lesssim e+d G_0 v w.                         \tag{8}
$$
In particular, the cost of uncertainty in the common denominator of $P$ is proportional to the **product** of the small coherences.

Now subtract at the two endpoints the redundant identity
$$
                          V^2 S=\bar P Q.
$$
Since $M\lesssim v^2$, $Q_*\le vw$, (6) gives
$$
 d S_*\lesssim v^2 (e+dG_0 v w)+v w|\Delta P|.
$$
At the endpoint attaining $w$ we have $|P|w=V|S|$. Thus $M w\le v S_*+w|\Delta P|$ even if the maxima occur at different endpoints. Combining, using $d\lesssim v^2$ and $w\lesssim v$,
$$
 d M w\lesssim v^3 e + d G_0 v^4 w + d v^2 w^3(M+G_0v^2).
$$
Absorb the last term proportional to $M$ since $v^2 w^2=o(1)$, and enlarge the constant on the $G_0$ term. We obtain
$$
                    d M w\lesssim v^3 e + d G_0 v^4 w.               \tag{9}
$$

## 5. A gap estimate including complex phases

Let $c(x,y,z)$ denote the difference of the singular values of the symmetric matrix with diagonal $x,y$ and off-diagonal $z$. Directly from trace and determinant,
$$
 c^2=|x|^2+|y|^2+2|z|^2-2|xy-z^2|
     =\min_{|\lambda|=1}\{|x-\lambda\bar y|^2+|z+\lambda\bar z|^2\}.
$$
In particular $||x|-|y||\le c\le |x|+|y|$ and $c$ is Lipschitz in the entries. We also have
$$
 |c(x,y,z)-c(x,y,z')|\lesssim |y|\frac{|z-z'|}{\max(|z|,|z'|)}.     \tag{10}
$$
A zero denominator means no change. For a relative change of at least $1/2$ the range bound suffices. Otherwise split into phase and radius changes. Rotating $z$ through angle $\phi$ is equivalent for $c$ to rotating $y$ through $-2\phi$ by unitary congruence. This costs at most a constant times $|y|$ times the relative change, by the chord bound for the normalized complex numbers.

For a pure radius change, let $c_+$ correspond to the larger radius and $c_-$ to the smaller. The minimum formula shows $c_+\ge c_-$. Testing the minimizing phase for $c_-$ at the larger radius gives
$$
 0\le c_+^2-c_-^2\le (\gamma^2-1)\min\{c_-^2,4|xy|\},
$$
where $\gamma$ is the ratio of radii. Indeed at the smaller minimizer the first term is at least $(|x|-|y|)^2$. If $|x|\le2|y|$, use $c_-\le3|y|$, including the zero case. Otherwise $c_->|x|/2$ and the second bound applies. This proves (10).

## 6. End of the modulus proof

Use the two Gram columns of (4),
$$
 (T_0,h_1,h_2,g)^t/\sqrt{T_0},\qquad (0,U,V,W)^t .
$$
The negative spin-flip matrix of these columns has
$$
 x=2(g-h_1h_2/T_0),\quad y=-2P,\quad
 z=\sqrt{T_0}W-(h_1V+h_2U)/\sqrt{T_0}.
$$
Consequently $c=u C$, and, using (7) and the range estimate,
$$
 G_0\lesssim C_*+M,\quad
 |\Delta x|+|\Delta y|\lesssim e+d w^2(M+G_0 v^2),\quad z_*\asymp w.   \tag{11}
$$
For the first bound absorb $O(G_0 v^2 w^2)$, and for the last use $z=\sqrt{T_0}W+O(v^2 w)$.

If $v\le e^{1/3}$, then $M\lesssim v^2$ and $|c-|x||\le |y|$ give $F\lesssim e^{2/3}+d C_*$. Otherwise put $\theta=d/v^2$. From
$$
 Vz=\sqrt{T_0}Q-(h_1V^2+h_2P)/\sqrt{T_0}
$$
and (6)–(8) we get $|\Delta(Vz)|\lesssim e+d v w$. Here $|\Delta h_i|=O(e)$ and $|\Delta P|=O(d)$. Since $|\Delta V|\lesssim d/v$, subtracting at the larger $V$ yields
$$
                        |\Delta z|\lesssim e/v+\theta w.
$$
Use ordinary Lipschitz continuity and (10) at fixed $x,y$, then change the diagonal entries. The cost for $z$ is at most $O(e/v+\theta\min(M,w))$, including $w=0$. By (11) the diagonal terms cost at most $O(e+d C_*+\theta\min(M,w))$ as well. Dividing by $u$ costs a further $O(d C_*)$.

Substitute $G_0\lesssim C_*+M$ into (9) and absorb $O(d M v^4 w)$. Either $M\lesssim C_* v^4$ or $d M w\lesssim v^3 e$. In the first case $\theta\min(M,w)\lesssim d C_*$. In the second,
$$
 (\theta\min(M,w))^2\le\theta^2 M w\lesssim d e/v\lesssim e\sqrt d.
$$
The same conclusion is immediate for $w=0$. Since $e/v\le e^{2/3}$ in this branch, both branches give
$$
 F\lesssim e^{2/3}+\sqrt{e\sqrt d}+d C_* .
$$
Multiply by $F$ and use $FC_*\lesssim e$ from (2). The quadratic inequality and $d\le1$ yield (1), contradicting divergence. This argument imposes no relation between the speeds of approach of the two powers, the two marginal impurities or the smaller eigenvalues.

## 7. Statistical conclusion

Average $(3v,3w,9vw^t)$ on pair events and $3v_z,3w_z$ on the separate references, omitting reference terms if $m=0$. Sphere second moments are $I/3$, giving unbiased estimates for the observed triple and the two powers. Weight the two squared Euclidean residuals by $n$ and $m$ respectively. The expected objective at the truth is bounded by an absolute constant by independence and boundedness. Use a fixed countable dense sequence of admissible parameters and take the first point within one unit of the infimum. This is measurable and the infimum agrees with that on the compact model by continuity. The triangle inequality gives $\mathbb E e^2\lesssim 1/n$ and $\mathbb E d^2\lesssim1/(1+m)$ between the fit and truth, using boundedness when $m=0$.

Output the fitted concurrence. Jensen and Hölder applied to (1) give the claimed risk bound, including the term $(\mathbb E e^2)^{1/4}(\mathbb E d^2)^{1/8}$. Together with the separately proposed ZC lower bound, the crossover is $m$ of order $n^{2/3}$ per side. The question asks for an absolute constant, not its optimal numerical value.
