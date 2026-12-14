# A certain Bell label excludes equality at signal coupling rank three

Denis Titov · Independent researcher · [Problem 80](https://openrsi.foundation/openrsi-physics/#task-frontier-boosted-bsm-opt)

## Result

Use a fixed passive network on finitely many modes with any vacuum extension, two single photons in orthogonal auxiliary columns, and photon counting. For signal isometries $A,B$ and auxiliary columns $c,d$, write $D=\{i:|c_i|^2+|d_i|^2>0\}$. All six columns are orthonormal. Let $r$ be the rank of $[A_D\ B_D]$. The four inputs are equiprobable Bell labels and erroneous identifications are forbidden.

**Theorem.** Suppose one of the labels is identified with conditional probability one. If $r=3$, the mean success probability is **strictly less than $5/8$**. In one of the two alternatives in the proof it is at most $7/12$. There is no mode cutoff. Combining this with the rank-at-most-two bound of [Bo Chen, #857](https://github.com/OpenRSI-Foundation/physics-commons/issues/857) gives a sharp $5/8$ cap for $r\le3$ under the certain-label hypothesis. No uniform gap at rank three is asserted.

The proof uses exact zero patterns, including bunched clicks. It does not assume polarization preservation or a detector partition. It leaves rank four and the rank-three case without a certain label unresolved.

## 1. A forced spatial split

Apply local choices of qubit coordinates to write the certain label as the singlet. The three other coefficient matrices are symmetric, Hilbert-Schmidt orthonormal and proportional to unitaries. They span the triplet. On output each singlet monomial must be absent from *every* triplet polynomial. This follows from positivity and certain unambiguous identification even if counts were originally grouped. We use commuting creation variables, so occupation normalization never changes the zeros.

For each detector $i$, the singlet-to-triplet matrix elements of its number operator vanish. Pulled back to the logical space this operator is
$$
 A_i^\dagger A_i\otimes I+I\otimes B_i^\dagger B_i+
 (|c_i|^2+|d_i|^2)I
$$
where subscripts denote rows. Terms moving a photon between distinct input groups leave the code with its fixed helper occupations. The singlet is an eigenvector. For two $2\times2$ matrices $X,Y$ this condition on $X\otimes I+I\otimes Y$ requires $X-Y$ scalar, by the identity $JY^T J^{-1}=\operatorname{tr}(Y)I-Y$ for the alternating matrix $J$. Both row projectors have least eigenvalue zero, so they coincide. Consequently every active signal row has $B_i=\lambda_i A_i$, $|\lambda_i|=1$. Both rows vanish at a silent detector.

Take any pair $i,j$ contributing to the signal singlet, i.e. $A_i,A_j$ independent and $\lambda_i\ne\lambda_j$. Such a pair exists since the signal singlet has norm one. In the full polynomials take the highest **total degree in the two detector variables** $x_i,x_j$. This multiplies the quadratic signal restriction by the top part of the common nonzero auxiliary polynomial $P=c(x)d(x)$, even if $P$ vanishes on that pair alone. The singlet factor is a nonzero multiple of $x_i x_j$. The triplet coefficients of $x_i^2,x_i x_j,x_j^2$ are proportional to the three independent symmetric tensors of the two rows with factors $\lambda_i,\lambda_i+\lambda_j,\lambda_j$ (up to nonzero constants). Pick a triplet linear combination killing the two squares. Disjoint support forces $\lambda_i+\lambda_j=0$. Every other active row is independent of at least one member of this pair. All phases therefore take just two opposite values.

Absorb a common phase into the second input. On the two groups of active rows the signal is now
$$
 A=2^{-1/2}\binom{U}{V},\qquad B=2^{-1/2}\binom{U}{-V}.
$$
Here $U,V$ are isometries by column orthogonality. The singlet has one signal photon per group. A normalized triplet has both signal photons in the first group or both in the second, in a coherent difference with magnitudes $1/\sqrt2$. This follows by expanding the two creation operators. The two group ranks on $D$ add to $r$, by adding and subtracting the columns. At $r=3$ take the first group to have rank one. Use the same input basis change for both qubits to make its touched direction the first coordinate. Call the two coordinates $a,b$ and the groups left and right. Right rows on $D$ span the two coordinates.

## 2. Auxiliary supports and silent detectors

Fix a touched left row $i$ and a touched right row $j$ independent of it. On the pair the singlet factor is $x_i x_j$ and the two triplet squares have independent coefficients. The restriction of $P$ thus has no adjacent occupied powers of $x_i$ in degree two. If the restriction vanishes, both nonzero rows $(c_i,d_i),(c_j,d_j)$ use the same coordinate axis. This last possibility must be excluded.

In fact, in the vanishing case the highest pair degree of $P$ is one. For example when both rows use the $c$ axis this part is $(c_i x_i+c_j x_j)d(x)$, with $d$ supported outside the pair. Its two adjacent terms violate disjointness by the same top-degree test. The other axis is identical. Hence either the rows use opposite coordinate axes, or both are mixed and $c_i d_j+d_i c_j=0$. A pure and a mixed row would give adjacent terms. These rules specify a unique partner line in both directions. They put all touched left rows on one auxiliary line and every touched nonparallel right row on its partner.

Consider a touched right row $k$ parallel in signal coordinates to $i$. Restrict to $i,j,k$. The singlet signal has only $x_i x_j$. The triplet mixed tensor of the two independent directions can be selected to give just $x_j x_k$. Write $P_{lm}$ for the ordinary monomial coefficient, including its multiplicity. If $P_{ii}\ne0$, a nonzero $P_{ik}$ would give the common monomial $x_i^2x_jx_k$. Hence $P_{ik}=0$, placing $k$ on the same partner line as $j$. In the opposite-axes case $P_{ij}\ne0$, and $P_{jk}=0$ follows by testing $x_i x_j^2 x_k$. Again $k$ lies on the partner line.

For a silent detector $t$, select exactly one $x_t$ and use the pair $i,j$. The remaining linear auxiliary coefficients $P_{it},P_{jt}$ cannot both be nonzero, by testing adjacent powers once more. Every nonzero silent auxiliary row lies on one of the two lines and can be assigned to that group. The two lines are orthogonal since the sum of the auxiliary row outer products is $I_2$ and both lines occur. In the mixed case the directions $(1,z),(1,-z)$ thus have $|z|=1$.

There are now unit helper modes $l,h$ supported on the left and right respectively, orthogonal to their local signal columns. The normalized two-photon auxiliary input is either **split**, one photon in each, or **bunched**, a superposition of $|2_l\rangle$ and $|2_h\rangle$ of equal weights. Phases are harmless below. These alternatives concern the auxiliary polynomial. The original inputs are two separate single photons.

## 3. Three local estimates

Use triplet coordinates $(A_0,B_0,C_0)$ in the normalized $20,11,02$ basis. An outcome with these amplitudes defines a row of squared norm $N=|A_0|^2+|B_0|^2+|C_0|^2$. Its symmetric matrix is
$$
 H=\begin{pmatrix}\sqrt2 A_0&B_0\\ B_0&\sqrt2 C_0\end{pmatrix}.
$$
Success requires the row to lie on one of three fixed orthogonal lines (the conjugate label directions). Then $HH^\dagger=NI$ and $N=|\det H|$. In each local experiment let $S$ be the sum of $N$ on such rows. The total over all rows is three by isometry. For a two-count signal-only measurement on isometry rows $(a_i,b_i)$, a distinct pair has $H=r_i^T r_j+r_j^T r_i$ with $r_i=(a_i,b_i)$, and a repeated pair has $H=\sqrt2 r_i^T r_i$. Thus
$$
 \sum|\det H|=\sum_{i<j}|a_i b_j-b_i a_j|^2=1. \tag{1}
$$

**Left port.** $S\le1$ for any fixed number of photons in $l$, including zero. Since $b$ vanishes on the support of $l$, the distributions on $20$ and $02$ need not be disjoint if $a$ also extends outside that support. Here is an argument allowing exactly that situation. With both signals inside the support the row has rank at most one. With two outside, each pair is the bare row times the auxiliary amplitude. With one outside and an internal record, replace the internal signal rows by the amplitudes of creating one internal signal photon on top of the auxiliaries, indexed by internal records. This replacement preserves their Gram matrix because the restricted signal columns annihilate the auxiliary input. For an outside row and a replacement row the two-photon formula is again their symmetric product. Apply (1) to the enlarged frame and sum only pairs containing outside rows. This is the determinant accounting of [#857](https://github.com/OpenRSI-Foundation/physics-commons/issues/857) applied to a single port.

**Any port with $m$ fixed helper photons in one orthogonal mode.** $S\le3-4/(2+m)$. Write $HH^\dagger=NI+J\cdot\sigma$ with Pauli matrices $\sigma$, so $|J|\le N$ and successful rows have $J=0$. For detector $i$ write its signal projector in amplitude coordinates as $s_i(I+v_i\cdot\sigma)/2$ with $s_i=|a_i|^2+|b_i|^2$. Take $v_i$ arbitrary unit when $s_i=0$. Then
$$
 \sum_n n_i J_n=2s_i v_i.
$$
Indeed the first moment in the triplet is a scalar helper contribution plus the lift of the signal projector on both photons. In the basis where the projector is diagonal the lift has entries $2s_i,s_i,0$, giving spin $2s_i$ along its axis. Unitary changes rotate the spin since $H\mapsto UHU^T$. Equivalently use conjugate projectors throughout if using ket coordinates. Taking the dot product with $v_i$ and summing gives $4\le(2+m)(3-S)$. This extends the unfiltered spin count of #857.

**Strict right-port bound for $m=2$.** In this case $S_4<2$. Equality in the preceding count requires every nonzero failing row to have all its clicks along the same Bloch direction. Choose independent signal rows $r_i,r_j$ touched by $h$. For the pattern $iiij$ the symmetric matrix is proportional to the symmetric product of $r_i$ and $r_j+(h_j/h_i)r_i$ by polynomial expansion. A symmetric product of independent vectors has zero spin only if the factors are orthogonal (put one on the first axis). For both $iiij$ and $ijjj$ to have zero spin would therefore force equality in Cauchy-Schwarz for the independent rows. At least one is a nonzero failure with two distinct Bloch directions.

With split auxiliaries the two triplet branches have disjoint counts $3+1,1+3$. Their total success summed over the three labels is at most $(1+5/3)/2=4/3$. Adding the certain label and dividing by four gives $7/12$.
## 4. The two-plus-two interference term

For bunched auxiliaries the four-count branches contribute at most $(1+S_4)/4$ to summed triplet success. The middle branch has coherent amplitude row
$$
 (W_s Y_t+\omega W'_t X_s)/2,\qquad |\omega|=1.
$$
Here $s,t$ index **all** local two-count records. $X,Y$ are bare signal triplet rows and $W,W'$ are amplitudes on $|2_l\rangle,|2_h\rangle$. Put $X_s=(x_s,y_s,z_s)$ and $Y_t=(A_t,B_t,C_t)$. Wherever $W_s\ne0$, $X_s=(x_s,0,0)$. Orthogonality gives $\sum_s \overline{W_s}x_s=0$ and $\sum_s |x_s|^2=\sum_s|W_s|^2=1$.

Sum the absolute determinants of the **unscaled** successful middle rows and call the sum $T$. For $W_s=0$ the contribution uses only the second determinant. For $W_s\ne0$ the determinant is
$$
 W_s^2\det H(Y_t)+2\omega W_s W'_t x_s C_t.
$$
The two bare terms cost at most two in total by (1). To obtain $P<5/8$ it suffices that
$$
 S_4+T<5,
$$
since then $P\le[1+(1+S_4+T)/4]/4<5/8$.

**At most one label line with middle coordinate zero.** For fixed $t$ with $C_t W'_t\ne0$, success with $W_s\ne0$ selects at most one value of $x_s/W_s$. Indeed the last two coordinates, after division by $W_s$, are fixed at $(B_t,C_t)$. If $B_t\ne0$, orthogonality of the two rows of $H$ fixes its first entry uniquely. If $B_t=0$, use the fixed label line hypothesis. Under the law $|W_s|^2$, the ratio has mean zero and second absolute moment at most one. On any set of mass $p$ on which it is constant, its integrated absolute value is at most $\sqrt{p(1-p)}\le1/2$ by pairing the ratio with the centered indicator. This bounds the total cross term by $\sum_t |W'_t C_t|\le1$. Thus $T\le3$ and strictness follows from $S_4<2$.

**Two label lines with middle coordinate zero.** The third is the middle axis. For the cross term to contribute on success we now need $B_t=0$. Use right-port signal columns $a,b$ and helper $h$, and let
$$
 E=\{i:a_i=0\},\quad v=\sum_E |b_i|^2,\quad z=\sum_E |h_i|^2,\qquad L=vz+(1-v)(1-z)/2.
$$
For ordered pairs, $|W'_t C_t|$ has weight $|h_i b_i|\,|h_j b_j|$ (sum both orders for distinct indices). On its support $B_t=0$ means $a_i/b_i=-a_j/b_j$. The zero ratio contributes at most $vz$. Nonzero opposite ratio classes with masses $p,q$ contribute $2pq\le(p+q)^2/2$, so together at most $(1-v)(1-z)/2$. Cauchy-Schwarz over $s$ now gives $T\le2+2L$. For $L\le1/2$ this suffices.

For $L>1/2$ we use complementary counts **in the four-photon experiment on the right**. A successful $20$ or $02$ amplitude must have an equal magnitude partner. With $20$ the count in $E$ is at most two, since $a$ vanishes there. With $02$ we have two photons in $b$ and two in $h$. Write $Q$ for the probability of three or four in $E$ for this input. As the middle coordinate has total weight one,
$$
 S_4\le1+2(1-Q).
$$
We prove $Q>L$. This couples a loss in the four-count experiment to precisely the potentially large interference term in the middle branch.

## 5. A count certificate on two modes

Let $k=|\langle b_E,h_E\rangle|^2$. By orthogonality on the full port the same overlap squared occurs on the complement, so $0\le k\le(1-v)(1-z)$. This two-dimensional compression retains an exchange term that would disappear from a model of independent counts. The generating polynomial for the count $N$ is
$$
 \mathbb E(1+t)^N=(1+vt)^2(1+zt)^2+4kt^2(1+vt)(1+zt)+k^2t^4.
$$
Indeed apply $I+t\Pi_E$ to each particle and take its matrix element on the normalized $22$ state. Expanding the permanent with each row and column repeated twice gives coefficients $1,4,1$ for zero, one and two exchanges. Consequently
$$
 Q=\mathbb E\left[ \binom N3-3\binom N4\right]
 =2(v+z)(vz+2k)-3((vz)^2+4vzk+k^2).
$$

For completeness, $Q-L\ge (2-v-z)/12$ when $L>1/2$. Set $r_0=2-v-z$, $u=(1-v)(1-z)$. Then $3vz>v+z$ implies $0\le r_0<2/3$, and $0\le u\le r_0^2/4\le r_0/6$. Concavity in $k$ reduces the estimate to $0,u$. At zero the difference is $vz(r_0-3u)-u/2$ and $vz>5/12$ suffices. At $u$ the difference is
$$
 r_0-r_0^2+(12r_0-15/2)u-18u^2 .
$$
It is concave in $u$, and at $u=r_0^2/4$ it equals
$r_0(8-23r_0+24r_0^2-9r_0^3)/8$.
The bracket is $2/3+3x+6x^2+9x^3$ for $x=2/3-r_0$; the other endpoint $u=0$ is immediate. [Counts.lean](Counts.lean) verifies the scalar bound. Rank two on the touched right rows excludes $z=1$, giving strictness. Thus $S_4+T<5$ in the remaining case too. This proves the theorem.

## Scope and provenance

* The task, the $5/8$ example of [Olivo and Grosshans](https://doi.org/10.1103/PhysRevA.98.042323), and the general first-moment background in [#365](https://github.com/OpenRSI-Foundation/physics-commons/issues/365) set the comparison. This argument does not lower the unrestricted bound.
* [Qiwei Du, #808](https://github.com/OpenRSI-Foundation/physics-commons/issues/808) treats a split of **each input qubit's two rails**. Here the two ports split sums and differences **across the two qubits**. They need not split either qubit. Section 4 uses a related opposite-ratio accounting. [Chen, #857](https://github.com/OpenRSI-Foundation/physics-commons/issues/857) gives the rank-two result and the local tools identified in Section 3. The rank-three theorem does not use those papers as black boxes.
* [Du's prior-work notes](https://github.com/da-qing-wa/physics-commons-problem80/blob/d4c066526bd2fc22ce7873f6de5f527a392f0f69/prior_work.md) report an earlier benchmark-run result for one certain label with at most seven outputs. This is a secondary description, not an independent verification. The present theorem has arbitrary finite output count and the rank hypothesis.
* The finite difference of measured moments and small matrix compression adapt the witness strategy of [PC-6222, #209](https://github.com/OpenRSI-Foundation/physics-commons/issues/209). See also [#414](https://github.com/OpenRSI-Foundation/physics-commons/issues/414) by a different contributor on count coincidences. No assumptions on electron emission enter the proof.
