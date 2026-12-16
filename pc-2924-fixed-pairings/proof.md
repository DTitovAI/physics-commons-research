# Proof of the fixed-pairing bound

Use the [test definitions](test.md). Set $e=2\sqrt\epsilon$. It suffices to prove the stronger support-sensitive bound. Assume $100000N(s^2+w)\epsilon<1$, since otherwise the fidelity conclusion is trivial. Thus $N(s^2+w)e^2<4\cdot10^{-5}$, in particular $se\le1/100$ and $Ne^2<2\cdot10^{-5}$. A single signed mean has error at most $2\epsilon=e^2/2$. Purify each source separately without giving its purification register to a device. Dilate the local binary measurements to reflections on a common space at each site with fixed pure ancillas. This is possible by using a separate ancillary register per setting. The repeater outcomes and the joint measurement signs in their own context can also be represented by commuting reflections on enlarged systems. All norms on vectors below are before measurement in the relevant dilation. Never multiply the incompatible joint and separate settings at the $B$ layer in an observed statistic. The outside $A$ marginal, including its fixed ancillas, is the same product in every setting.

## 1. Two-axis calibration

Write $\psi$ for the initial purified vector. At a fixed site omit indices. In the bypass with separate measurements put $F_p=b_p T_p$ for $p=x,z$. Then $\{F_x,F_z\}=0$ and $F_x^2+F_z^2=2I$ exactly, even for untrusted reflections. By (2),
$$
 \|(X-F_x)\psi\|^2+\|(Z-F_z)\psi\|^2
  =4-2\langle XF_x+ZF_z\rangle\le 8\sqrt2\,\epsilon\le4e^2.           \tag{4}
$$
Commuting across the cut and replacing products in reverse order costs at most $(1+\sqrt2)\sqrt2(2e)<7e$, so $\|\{X,Z\}\psi\|\le7e$. For example $XZ\psi$ differs from $F_zF_x\psi$ by at most the $Z$ error plus $\sqrt2$ times the $X$ error.

Let $T'_p=\operatorname{sign}(T_p)$ on the $B$ leaf, choosing $+1$ at zero. Since the physical $A$ reflection commutes with $F_p$, spectrally $||T_p|-I|$ on the vector has norm at most the corresponding error in (4). Consequently
$$
 \|(T'_p-T_p)\psi\|\le2e,\qquad
 \|(A_p-b_p T'_p)\psi\|\le4e,\qquad
 \|\{T'_x,T'_z\}\psi\|\le23e,                                      \tag{5}
$$
where $A_x=X,A_z=Z$. The last inequality moves the two products across the cut with cost at most $16e$ and cancels the commuting repeater signs. This also provides reflection mirrors for $X,Z$ on the complement of the $A$ leaf. Since $T'_p$ is on $B$ alone, its anticommutator bound depends only on the fixed $B$ marginal.

## 2. One orientation for the entire network

For each leaf put $u_i=X_i Z_i\psi_i$, $v_i=Y_i\psi_i$ for its individual purified input source and let $a_i=\langle u_i,v_i\rangle$. The real part has magnitude at most $12e$. Indeed $a_i=\langle Z_i X_i Y_i\rangle$. Cycling $Z_i$, then $X_i$, from first to last via (5) costs at most $16e$ (replace on the bra and the ket). Reversing $Z_i X_i$ in $\langle Y_i Z_i X_i\rangle$ costs $7e$. This leaves $-\overline{a_i}$ up to $23e$.

On the joint route for pair $1,j$, $\|(Q_p-c_p)\psi\|\le e$ for all three words. Moving $Q_z$ then $Q_x$ onto the signs gives
$$
 \|(X_1 Z_1 X_j Z_j+Y_1 Y_j)\psi\|\le3e .
$$
Here one multiplies by $X_R$ to cancel the spectators, using $c_x c_z=-c_y$. Independence gives $\operatorname{Re}(a_1 a_j)\le-1+9e^2/2$. Hence $\operatorname{Im}(a_1)\operatorname{Im}(a_j)\ge1-149e^2$. Since $|a_i|\le1$, for one sign $\sigma$ shared by every leaf,
$$
 \|(Y_i-i\sigma X_i Z_i)\psi\|\le18e.                                  \tag{6}
$$
For later use every pair of distinct axes on an input leaf has anticommutator norm on $\psi$ at most $51e$. For $Y$ against $P=X$ or $Z$, put $D=Y-i\sigma XZ$. In $DP\psi$ transfer the rightmost $P$ to its commuting mirror with cost $2(4e)$. Bound the two terms with $D$ by $2(18e)+8e$ altogether. The anticommutator of $P$ with $XZ$ costs $7e$ since $\{X,Z\}$ commutes with both axes.

## 3. Calibration to second order in the real Gram matrix

This is needed to retain linear infidelity with only two binary settings per output site. Let $G_i$ be the Gram matrix of the four vectors $P\psi_i$ for $P=I,X_i,Y_i,Z_i$. For any input leaf choose a star pair containing it. Denote the two endpoints by $i,j$ in either order. Write $Q_p=A_{ip}A_{jp}D_p$ with $D_x=D_y=X_R$ and $D_z=I$. Then
$$
 F'_p=c_p A_{jp}D_p,\qquad \|(A_{ip}-F'_p)\psi\|\le e .
$$
For $p\ne q$ the two crossed means $\langle A_{ip} F'_q\rangle$ and $\langle F'_p A_{iq}\rangle$ are each at most $e^2/2$ in absolute value by the one-axis changes. Expanding the inner product of the two errors gives
$$
 |\langle A_{ip}A_{iq}\rangle+\langle F'_p F'_q\rangle|\le 2e^2.
$$
The real part of the second expectation equals
$$
 -\big\langle c_r D_pD_q \{A_{jp},A_{jq}\}/2\big\rangle,
$$
where $r$ is the remaining axis. Replace $c_r$ **on the bra** by $Q_r$ with cost at most $e(51e/2)$. The remaining expectation factors over the independent inputs, with a lone $A_{ir}$ on site $i$, so it is bounded by $e^2/2$ in modulus. The imaginary part of the original $\langle A_{ip} A_{iq}\rangle$ costs at most $e$, just replacing $A_{iq}$ by the commuting $F'_q$. Entries involving identity are controlled by single means. Thus
$$
 \|\operatorname{Re}G_i-I\|\le 96e^2,\qquad
 \|G_i-I\|\le 7e.                                                    \tag{7}
$$
Use maximum absolute row sums, with diagonal exactly one. Real and imaginary parts are entrywise.

For any set of $k\le s$ sites the word Gram matrix is the tensor product. For real unit coefficient vectors, first-order terms see only the real parts in (7), and higher-order terms in the expansion about identity cost at most
$\frac12(7ke)^2\exp(7ke)$. It follows that
$$
 \|M_{ip}\psi\|^2\le1+150s^2 e^2.                                    \tag{8}
$$
The statement is unchanged on the gate run since the reference marginal is unchanged. This step uses independence, even for a gate entangling every port.

## 4. Local extraction and basis change

For reflections $X,Z$ and $P_\pm=(I\pm Z)/2$, use the isometry
$$
       W\xi=|0\rangle P_+\xi+|1\rangle X P_-\xi .
$$
It intertwines $Z$ exactly, and the two components give
$\|(WX-\sigma_x W)\psi\|=\|\{X,Z\}\psi\|/\sqrt2$.
Apply this at $A_i$ with $X_i,Z_i$ and at $B_i$ with $T'_{ix},T'_{iz}$. Include any appended ancillas in the physical-to-extracted isometries. On $A$, the errors for the three axes against $\sigma_x,\sigma\sigma_y,\sigma_z$ are at most $5e,23e,0$. For $Y$ use (6) and move $Z$ through the anticommutator in the $X$ estimate. On $B$, the error for $T_p$ against its ideal real axis is at most $2e+23e/\sqrt2<19e$.

To bound the replacement of a whole $M_{ip}$, consider the local linear maps on a four-dimensional coefficient space with columns $W P\psi_i$ and $\sigma_P^{(\sigma)}W\psi_i$, respectively. The latter notation includes oriented $Y$ and identity. Their difference has norm at most $24e$ by the sum of squared column errors. Their norms are bounded by $\sqrt{1+7e}$ and $\sqrt{1+7e}+24e$. Telescoping the tensor product on the at most $s$ relevant sites costs at most
$$
 24 s e\exp(27.5 s e)\le32s e.
$$
This is a bound on the vector for the actual input ensemble, with arbitrary purification. It remains true after the physical operation, dilated repeater measurements, and processing of the other systems, by isometry or directly by the unchanged marginal. It replaces $M_{ip}$ by $R^{(\sigma)}_{ip}=(U_\sigma^\dagger\sigma_{ip} U_\sigma)^T$ on the extracted references.

## 5. Logical fidelity on the actual sources

For each output implement a fixed local decoder $\mathcal O_i$ by taking the actual fresh $D_i B_i$ state, applying the actual repeater on the physical output and $D_i$, extracting with $W_{B_i}$, then applying the Pauli correction whose conjugation signs on $X,Z$ are $b_{ix},b_{iz}$. Trace out auxiliaries. Thus $\mathcal O_i$ is CPTP on the entire port without a support-continuity hypothesis. This is a local channel for the certification conclusion. Data collection required no feedforward to the leaves.

Keep a purification of the branch with all records. Before the exterior isometries, in a dilation controlled by the repeater signs, (3), (8), and $T_{ix}^2+T_{iz}^2=2I$ give
$$
 \sum_{i,p}\|(M_{ip}-b_{ip}T_{ip})\psi_{\rm run}\|^2
 \le N(300s^2+3w)e^2.                                              \tag{9}
$$
Indeed each signed score differs from one by at most $2\sqrt2 w\epsilon$ and there are two axes per site. The sum of squares identity avoids claiming either tilt is an exact reflection. These comparisons use the unconditioned, normalized vector.

Let $\Psi$ denote the extracted, corrected vector with records kept. The output substitution of Section 4 still costs $19e$ per axis. Undoing the correction gives precisely the corresponding sign, and the unconditioned $B_i$ marginal before correction is fixed by no signalling. Use the triangle inequality in the direct sum of the $2N$ vector spaces to obtain
$$
 \left(\sum_{i,p}\|(R^{(\sigma)}_{ip}-\sigma_{ip}^{\rm out})\Psi\|^2\right)^{1/2}
 \le e\left(\sqrt{N(300s^2+3w)}+\sqrt{2N}(32s+19)\right).
$$
The commuting stabilizer violations bound the probability outside the joint good line. Its square root is at most half the right hand side. All statements also apply on the reference run with identity as target.

## 6. From the actual sources to product input channels

At each $A_i$ the reflection mirror $b_{ip}T'_{ip}$ in (5) acts on the complement on the bypass. Take its matrix element in all independent ancillary states except the source $A_i C_i$, yielding a Hermitian contraction on $C_i$. The overlap with $A_{ip}$ is at least $1-8e^2$ by (5). Thus the norm of its difference from $A_{ip}$ on the source is at most $4e$. Taking the sign as in (5) gives reflections on $C_i$ with mismatch at most $8e$ for $X,Z$. No mirror is applied to the purifying register of $A_i C_i$. The two reflections have anticommutator error at most $(7+4\cdot8)e=39e$ by transferring products. Their swap isometry $\widehat W_i$ therefore has $X$ error at most $28e$ and zero $Z$ error.

Extracting on both sides of this source gives Bell mismatch norms at most $41e$ and $8e$ for $X,Z$. The probability outside the Bell line is at most $(41^2+8^2)e^2/4\le437e^2$. Project all pairs onto Bell lines and normalize. The resulting product of Bell pairs with product auxiliary vectors differs in vector norm from the original extracted source by at most $\sqrt{874N}\, e\le30\sqrt N e$. This follows from the union bound and $2-2\sqrt{1-x}\le2x$. The projection is nonzero in the stated small-error range.

Let $\xi_i$ be the port auxiliary marginal of the normalized projected vector on link $i$. Define
$$
 \mathcal I_i(\rho)=L_i(\rho\otimes\xi_i),\qquad
 L_i(S)=\widehat W_i^\dagger S\widehat W_i+
 \operatorname{tr}[(I-\widehat W_i\widehat W_i^\dagger)S]\,\rho_* ,
$$
with any fixed physical density $\rho_*$. This is a channel and $L_i$ left-inverts the isometry. Applying the same dilations of these left inverses and of the chosen route and decoders to both input vectors preserves their vector distance. On the unprojected input we recover the actual-source reduced state of Section 5. On the projected one we obtain exactly $J_0$ or $J_1$ after discarding auxiliaries. Projecting the dilated vectors onto the bad subspace now proves
$$
 \sqrt{1-F}\le e\sqrt N\left(
 \tfrac12\sqrt{300s^2+3w}+(32s+19)/\sqrt2+30\right).                \tag{10}
$$
The bracket is at most $80\sqrt{s^2+w}$ for $s,w\ge1$. This implies (1) with room to spare. In the trivial range one can use the same interface prescription with arbitrary default auxiliary states if a projection vanishes. Both routes always use identical interfaces.

The construction tests an effective channel. It makes no assertion about the action on every possible hidden ancilla, any particular dilation of the gate, or extraction by a trusted laboratory procedure.
