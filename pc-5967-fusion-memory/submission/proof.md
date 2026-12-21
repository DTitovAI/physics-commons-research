# A correlation threshold for a sequential photonic fusion memory

Denis Titov · Independent researcher · [PC-5967](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5967)

## 1. Result

Consider the specific fault-tolerant memory below. A spin produces Bell links in time order. A hard decoder acts on groups of five links before the usual outer levels of a concatenated five-qubit code. The code has distance $d=3^\ell$ on $5^\ell$ wires. Every physical link can have all three nonidentity Pauli faults. The parameter $p$ is the stationary probability of a nonidentity spin fault. Between emissions the Pauli label persists with probability $r$ and otherwise is independently redrawn. For exponential memory with spacing $\Delta$, $r=e^{-\Delta/\tau}$, where $\tau$ is the bath correlation time. Corruption of the fusion labels is included separately.

**One exact threshold.** At $p=3/4$ each link alone is completely depolarizing. With the link frames and recovery specified below, even without any bath resets, the logical error tends to zero precisely when
$$
                       r^2 v^3>\sqrt{2/3}.                                  \tag{1}
$$
Here $v\in[0,1]$ is the net depolarizing visibility of the independent fusion-label noise on a wire. At $v=1$ the critical persistence is $(2/3)^{1/4}=0.9036020036\ldots$, or $\tau/\Delta>9.86521\ldots$ for suppression. At equality the error stays positive. Below the threshold in persistence, the limiting one-layer logical error is $3/4$. This reverses the intuition that resetting the bath more often must improve reliability.

With independent hidden states at five-link block boundaries, ideal fusion labels, $p=3/4$ and constant $r$, the inner recovery attains the **best possible five-link success probability** among fixed local Clifford frames, wire orders and arbitrary syndrome-only Pauli decisions. This also yields the optimal suppression threshold with an identical inner policy on every block, an isotropic hard interface and the fixed outer decoder. We give a finite integer proof of that optimization. The no-reset result for the specified decoder does not assume an optimal global decoder.

Section 4 gives a threshold curve for every $0\le p\le3/4$ with block-boundary refresh, including partial within-block resets, and an exact local maximum-likelihood alternative. The mechanism is hidden in a one-site error histogram.

## 2. Circuit, faults and resources

Work modulo Pauli phases. Identify $I,X,Z,Y$ with $0,1,2,3$ in $\mathbb F_2^2$, addition denoted by $\oplus$. A symmetric Pauli law with visibility $t$ is
$$
        \pi(t)=\tfrac14(1+3t,1-t,1-t,1-t).
$$
All three nontrivial character expectations equal $t$. Independent sums multiply these visibilities. Set $u=1-4p/3$.

Prepare a spin in $|+\rangle$ and use it as control of two successive emissions, modeled by CNOT gates to fresh photonic qubits initialized to $|0\rangle$. Between the gates a Pauli $X^x Z^z$ acts on the spin. Measure the spin in the $X$ basis and apply a $Z$ byproduct for the minus outcome on the second photon. The resulting pair is $(I\otimes X^xZ^z)|\Phi^+\rangle$ up to phase. Indeed, the photon labels before spin measurement are $a,a\oplus x$ with a relative phase $(-1)^{az}$. The measurement outcome is fair and supplies no fault information. This is a Bell graph state up to local Clifford gates. Spin preparation is repeated on every link.

The hidden spin error word has probability
$$
 \Pr(w)=\pi(u)_{w_1}\prod_j\left[r_j\,{\bf1}_{w_{j+1}=w_j}+
                              (1-r_j)\pi(u)_{w_{j+1}}\right].                \tag{2}
$$
All random choices in this transition construction are fresh. Use $r_j=(1-s_j)e^{-\Delta_j/\tau}$ for a bath refresh with independent probability $s_j$. The covariance of two nonidentity indicators is $p(1-p)\prod r_j$ over the intervening gaps, by conditioning on whether a refresh occurred. Reinitializing a spin need not reset its bath. Only the schedule and law are supplied to the decoder.

On link $j$, apply $C_j^*\otimes C_j$ to the pair. The good pair is invariant and the Pauli label is permuted by the single-qubit Clifford $C_j$. Use identity on the first four and
$$
                R:X\mapsto Y,\quad Z\mapsto X,\quad Y\mapsto Z
$$
on the fifth. Thus $R^3=I$ and $I+R=R^2$ on binary labels. Here $I$ in a map denotes the identity map.

**Fusion layer.** Use a prepared encoded Bell pair of the concatenated code. For each wire, Bell-fuse its input half with one half of the sequential pair and Bell-fuse the remaining half with the data wire. Summing the two Bell labels gives the effective transversal Bell measurement, with the link Pauli added. The identity follows by two ordinary teleportations, since the Pauli transpose changes at most a sign. Allow each fusion to have an independent symmetric Pauli shift on its classical label, with visibilities $v_1,v_2$. Thus $v=v_1v_2$. The observed error is
$$
                    e_j=C_j(w_j)\oplus b_j,\qquad b_j\sim\pi(v)
$$
independently of the hidden process. An unflagged random replacement of a Bell label with probability $h$ gives visibility $1-h$. A shift with total nonidentity probability $q$ has visibility $1-4q/3$. The net shift can also include independent depolarizing link faults.

For an ideal encoded input, the transversal Bell outcomes before corruption give a Pauli label in the normalizer of the code. To see this, the induced map from input to output is proportional to the code-space compression of the outcome Pauli, with a known transpose convention. The compression vanishes off the normalizer and is a logical Pauli on it, so the ideal labels are uniform on the normalizer. The first redundant swap labels are fair. Hence the syndrome computed from the sums is exactly the syndrome of the **combined** error. Subtracting a correction with that syndrome yields an estimated ideal normalizer label. The difference between the true and estimated encoded frame is the logical class of the residual error. Detector errors corrupt this same syndrome. No clean extra syndrome is given to the decoder. The calculation also applies to a logical input entangled with a reference.

We assume ideal encoded stabilizer seeds, local frame operations, memory and deterministic Bell projections apart from the specified label noise. Stabilizer resources can be specified by the ordinary encoding Clifford on both halves of a Bell pair, with conjugation on the input half. These are explicit noiseless resource assumptions. This link-noise threshold is not a model of probabilistic all-linear-optical fusion, lost data photons, arbitrary spin gate noise or noisy seed factories. Each layer costs $5^\ell$ sequential pairs, $2\cdot5^\ell$ fusions and one encoded Bell seed. The code corrects arbitrary individual Pauli types under its usual recovery. Our correlation-adapted inner decision intentionally trades some isolated-error corrections for burst corrections.

## 3. Propagation through the hard decoder

Use stabilizers in order
$$
              XZZXI,\quad IXZZX,\quad XIXZZ,\quad ZXIXZ.
$$
Number their syndrome bits starting at bit zero, using one for anticommutation. The logical representatives are $XXXXX,ZZZZZ$. For a word $e$ let $s(e)$ be its syndrome as an integer, and let $l(e)=\bigoplus_j e_j$. On a normalizer word $l$ is its logical label by commutation with the two logical representatives. Every pair $(s,l)$ is available. For example start with a single-error syndrome representative or zero, then change the logical label by a logical Pauli.

A hard decoder reports the residual $l(e)\oplus D(s(e))$ in this error analysis. Operationally it picks a representative with the observed syndrome and label $D(s)$. Define the binary-linear function by its values on the four syndrome basis vectors,
$$
 D(1)=1,\qquad D(2)=3,\qquad D(4)=3,\qquad D(8)=1 .
$$
The ordered table from syndrome 0 through 15 is
$$
             (0,1,3,2,3,2,0,1,1,0,2,3,2,3,1,0).
$$
Evaluating $l\oplus D(s)$ on single-site $X,Z$ generators gives maps $(0,0,R,I,R)$ on the **physical** labels. The fifth hidden label was rotated by $R$ before entering this list. Consequently the inner logical error is
$$
 R(w_3\oplus w_4)\ \oplus\ R^2(w_4\oplus w_5)\
     \oplus R b_3\oplus b_4\oplus R b_5.                                     \tag{3}
$$
In particular a common Pauli on the entire five-link history cancels. The program checks (3) on every hidden word. Linearity gives the additional fusion term.

For $p=3/4$, a hidden transition can be written $w_{j+1}=w_j\oplus z_j$ with **independent** $z_j\sim\pi(r_j)$, because the conditional increment distribution is independent of the present value. Equation (3) now gives independent residuals on disjoint five-link blocks, even across an uninterrupted emission stream. Their visibilities are $r_3r_4v^3$ with gap numbering restarted in each block. In this case an arbitrary reset on a boundary or on either of the first two internal gaps has no effect. A certain reset on gap 3 or 4 destroys the logical signal of that block. A reset after every fifth pair preserves (1), while a reset after each pair prevents suppression.

At upper levels use the usual single-error recovery for the same code. Physical Bell outcomes determine the inner syndrome, then the syndrome at the next level after subtracting the estimated inner errors, recursively. Independent logical Clifford randomizations can be inserted at the block boundaries to replace any residual Pauli law by the isotropic law with the same failure probability. Concretely, rotate the intended block input by a uniformly chosen cyclic permutation of its logical axes and undo that rotation after correcting in the physical error frame. This conjugates the residual without changing its probability of identity. These are fixed-before-fault choices in the encoding and decoding Cliffords. The randomization label and inner syndrome are discarded for higher-level decisions. In (3) with uniform hidden labels the residual is already isotropic.

For five independent inputs of visibility $t$, counts of correctly decoded words by Hamming weight zero through five are
$(1,15,0,60,135,45)$. These follow by counting the 16 stabilizers and their products with the 15 single errors, or by the direct enumeration below. Multiplying the counts by $[(1+3t)/4]^{5-j}[(1-t)/4]^j$ and summing gives the next visibility
$$
                            f(t)=(5t^3-3t^5)/2.
$$
If $t$ is the inner visibility, the logical failure probability is
$$
                 P_\ell=\frac34[1-f^{\circ(\ell-1)}(t)].                    \tag{4}
$$
For $0\le t\le1$ the nontrivial fixed point is $t_c=\sqrt{2/3}$. Factoring $f(t)-t=-t(3t^2-2)(t^2-1)/2$ proves strict decrease of the error with distance for $t_c<t<1$, convergence to zero in that regime, and failure of suppression for $t\le t_c$. Negative physical $t\ge-1/3$ also converges to zero visibility by oddness. The corresponding ordinary independent error threshold is $(3-\sqrt6)/4$. Near $t=1$ the error map starts with $10P^2$. Thus any fixed inner visibility above threshold gives at least doubly exponential suppression in the number of remaining levels (the error-free case is immediate). Polynomially many independent layers in distance are allowed by a union bound. With independent isotropic layers the end-to-end visibility is exactly the product.
## 4. Arbitrary fault rate and reset schedules

Now reset the bath independently at each block boundary and use the same four-gap schedule inside each block. Let $a=r_3$ and $b=r_4$. For the linear decoder the exact inner visibility is
$$
        t=v^3[ab+(a+b-2ab)u^2+(1-a)(1-b)u^3].                                \tag{5}
$$
Indeed the three hidden terms in (3) have coefficients $R,I,R^2$. On any nonzero test character these give three distinct nonzero characters, with total binary sum zero. Retaining both transitions contributes 1. Retaining just one gives two independent labels with the same nonzero test character on each, hence $u^2$. Redrawing twice gives $u^3$. The three independent label errors multiply every character by $v^3$. This proves isotropy and (5).

The criterion is again $t>t_c$. Formula (5) is nondecreasing in $a,b,u$ in the stated range, as one sees by interpolating between $u^3,u^2,1$. For instance if $v^3\le t_c$ the linear rule cannot suppress the error even at $p=0$. Otherwise, for $ab v^3>t_c$ it works over the entire specified range of $p$. When $ab v^3\le t_c<v^3$ the threshold is $p=3(1-u_*)/4$ with $u_*$ the unique root in $[0,1]$ of (5) set equal to $t_c$, with suppression on the smaller-$p$ side. For independent faults the linear rule uses $u^3 v^3$ and need not be a good choice.

To change the inner decision, form a 16 by 4 table $P_{s,h}$ from (2). Rotate each of the $4^5$ words, convolve the resulting distribution with $\pi(v)$ on each wire and bin by syndrome $s$ and logical offset $h$. This is the full joint distribution on one block, summed over stabilizer representatives. The best syndrome-only decision for that frame is any maximizing offset in each row. Its success is
$$
               S_{\rm ML}=\sum_s\max_h P_{s,h}.
$$
For a predetermined table use $S_D=\sum_s P_{s,D(s)}$. After the independent axis randomizations of Section 3, use (4) with $t=(4S-1)/3$. This gives a finite threshold test for arbitrary $p$, schedule and $v$ under block refresh. The optimality here is for local probability of correct decoding. The outer rule does not use soft syndrome information.

## 5. Sharpness of the inner decision at maximal marginal noise

Set $p=3/4$, $v=1$ and use common persistence $r$. We prove the upper bound $S\le (1+3r^2)/4$ by an exhaustive count small enough to reproduce with integer arithmetic. The encoder may permute the five wires and choose any one-qubit Clifford frame per link. The decoder may make any Pauli decision given the four-bit syndrome. Randomizing among such strategies cannot improve the bound.

Fix an order and frame. For a word $w$, let $m$ be the number of equal neighboring pairs before rotation. Expand the transition law by choosing the subset of gaps that retain their labels. A subset of size $k$ consistent with the word contributes
$$
                    r^k(1-r)^{4-k}/4^{5-k}
$$
to its probability. A redraw is allowed to return the old label. Thus the integer count for that word at $k$ is $\binom m k$. For a given $k$ sum the counts within each bin $(s,h)$ and sum the 16 row maxima. This even allows different decisions at different $k$ for the upper bound.

Here are details of the finite certificate in check.py.

1. All permutations of the three nonzero labels are available. A common relabeling of the hidden word leaves its law invariant, so the first frame can be fixed to identity, leaving $6^4$ choices.
2. All 120 wire orders reduce to the standard order. For each order the program produces a local relabeling mapping the permuted stabilizer space back onto the original binary stabilizer space. It builds the five relabelings in order, rejecting a prefix only if a generator image has no extension in the 16-element space. Four independent images in that space suffice by invertibility. These local symplectic maps biject the syndrome classes and the four stabilizer cosets within each class. Signs of generators are immaterial to these error partitions. The extra relabeling can be absorbed into the frames.
3. Over the $1296$ frames the maxima of the five integer totals for $k=0,1,2,3,4$ are respectively
$$
                           256,\quad256,\quad144,\quad40,\quad4 .
$$
The specific frame and the single table in Section 3 attain all five simultaneously. Multiplying by the nonnegative subset weights above and summing gives $(1+3r^2)/4$, including the endpoints. This is also the success computed directly from (3).

With independent block refresh, identical inner policy, independent twirling and the stated outer rule, this proves the threshold claim. It does not bound joint decoding across blocks or assert frame optimality for a different noise law.

Two comparisons show why the ingredients matter. With no frame changes, adding a common hidden Pauli to all five sites preserves both the probability and the syndrome but shifts the logical offset by that Pauli. Even the optimal inner success is then $1/4$. With the fifth-site rotation but the usual single-error decision, counts of correct words grouped by the number of unequal neighbors are $(1,15,57,93,90)$. Multiplication by $(1+3r)^{4-j}(1-r)^j/4^5$ gives
$$
               S_{\rm blind}=\tfrac14+\tfrac{3}{16}r^2(1-r).
$$
The resulting visibility after twirling is at most $1/27$, far below threshold.

## 6. Examples and scope

With boundary refresh the following one-block failure probabilities are rounded from exact rational sums.

| $p$ | $r$ | $v$ | Linear | Single-error | Local ML |
|---|---|---|---|---|---|
| 0.75 | 0.95 | 1 | 0.073125 | 0.741539 | 0.073125 |
| 0.75 | 0.95 | 0.99 | 0.093229 | 0.735737 | 0.093229 |
| 0.10 | 0.95 | 1 | 0.018388 | 0.100256 | 0.018388 |
| 0.10 | 0 | 1 | 0.261778 | 0.079508 | 0.079508 |

At the first setting, (4) gives linear-decoder error about $1.15301\cdot10^{-7}$ at distance 729, while the single-error choice at the bottom approaches $3/4$. This is a theoretical scaling example. The overhead and ideal resources matter. In particular, the uninterrupted-stream proof uses the uniform hidden law. For general nonuniform faults the differences of neighboring labels can be dependent, so the same independent-block recursion requires the specified boundary refresh or another proof.

See review.md for the comparison with earlier work, including the previous restricted construction in [#338](https://github.com/OpenRSI-Foundation/physics-commons/issues/338).
