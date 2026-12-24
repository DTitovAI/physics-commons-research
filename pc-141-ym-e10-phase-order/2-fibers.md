# 2. What a partial phase specification determines

Use the setting of [the theorem](proof.md). We allow even an empty list of markers. A marker is a real local mean inequality $p_i(x)\le0$, with constants allowed. Intervals, equality to prescribed readings, and complex readings are covered by separate real inequalities. Pad finite lists with zero. Let $F=\{x:p_i(x)\le0\ \forall i\}$. This is a closed subset of the compact character space. Identification of the physical phase as a member of $F$ needs independent justification. Additional closed constraints expressible through the recovered order space may also be imposed via uniform approximation.

For the gap $\gamma(x)$ take the infimum of the spectrum on $\Omega_x^\perp$, with $+\infty$ for a trivial complement. For $0<q<1$ and the list $W_j$ of **all finite rational complex combinations** in $\mathcal A$ define
$$
 d_q=-h^{-1}\log q,\qquad
 g_{j,q}(x)=K_x(DW_j,h)-qK_x(DW_j,0).
$$
Each $g$ is a continuous real mean with known word representation. Translate the entire reflected concatenation into positive time as in [section 1](1-order.md). Then
$$
 \gamma(x)\ge d_q\quad\Longleftrightarrow\quad
 g_{j,q}(x)\le0\ \text{for every }j. \tag{4}
$$
Indeed $D$ kills precisely the vacuum in a phase. Its range on the local span is dense in the complement since $I-e^{-hH_x}$ is bounded self-adjoint with that kernel. On the range the inequality is the quadratic form bound for $e^{-hH_x}\le q I$. Boundedness extends it to the complement. Spectral calculus gives (4), including continuous spectral edges, even when there is no gap at all. Conversely the spectral bound implies every test. In particular superlevel sets of $\gamma$ are closed. A test exactly at the proposed threshold includes equality.

## A number computed without pointwise multiplication of labels

For a finite list $f_i$ of real means let
$$
 B(f_1,\ldots,f_k)=
 \inf_{\substack{v\ \text{local real mean}\\ M(f_i-v)\le0\ (1\le i\le k)}}
                 [-M(-v)] .
$$
The admissible $v$ can be taken from the real parts of the countable rational word span. By (2),
$$
 B(f_1,\ldots,f_k)=\min_{x\in X}\max_{1\le i\le k} f_i(x). \tag{5}
$$
Every admissible $v$ majorizes the maximum everywhere. Uniform approximation of that continuous maximum followed by a small upward rational shift supplies arbitrarily close majorants. In particular this operation involves only the signed comparisons (3), even for lists whose members do not commute as operators. There are no products of phase expectations in the input.

A sequence of continuous mean constraints is called feasible here if a **single** point obeys every one. It is feasible exactly when $B(0,f_1,\ldots,f_n)=0$ for every $n$. Every minimum is attained by compactness. The finite feasible sets are nested compact sets. Thus infeasibility always has a finite sublist with a strictly positive minimax obstruction. Certification of the *value* of that obstruction may still require infinitely many mixed readings.

## Two exact threshold tests

First check feasibility of the markers alone. Report inconsistency if this fails. Otherwise:

1. **Possible.** Some point of $F$ has gap at least $d_q$ if and only if the combined list of all $p_i$ and $g_{j,q}$ is feasible.
2. **Guaranteed.** Every point of $F$ has gap at least $d_q$ if and only if, for each $j$ and each positive rational $b$, the markers together with the extra constraint $b-g_{j,q}\le0$ are infeasible.

For the second assertion a failure is witnessed by one strictly positive $g_{j,q}$, which exceeds some such $b$. The feasibility theorem and (4) prove both directions of both assertions. Equivalently, for a fixed $j$ one can recover
$$
 \max_F g_{j,q}
 =-\lim_{n\to\infty}B(-g_{j,q},n p_1-g_{j,q},\ldots,n p_n-g_{j,q}).
$$
Indeed the negatives of the finite minima are the maxima on $X$ of $g_{j,q}-n\max(0,p_1,\dots,p_n)$. They decrease and are bounded below by the maximum on $F$. Any converging subsequence of maximizing points has its limit in $F$, by boundedness of $g_{j,q}$. This proves equality.

Taking the supremum of the possible thresholds, adjoining zero, yields $\max_F\gamma$ by compactness and closed superlevels. For the guaranteed thresholds one gets $\inf_F\gamma$, without needing a minimizer. Rational $q$ suffice to determine the endpoints. These endpoints do not assert that intermediate gaps occur. With a singleton $F$ they recover the selected gap exactly, including when the mixed gap is zero. With no markers the lower endpoint is the familiar worst-phase bound. Neither a nonempty compatible set nor its upper endpoint proves that an unmarked distinguished state attains that endpoint.

Formula (4) implies the common rate $\langle v,e^{-tH_x}v\rangle\le e^{-d_q t}\|v\|^2$ for every $t\ge0$ and every $v\perp\Omega_x$ in each certified phase. For original test words subtract $m_x(A)\Omega_x$ there. The same operator estimate controls cross terms by Cauchy–Schwarz and transfers to the physical space under the stated intertwining. Local totality is the step that rules out an unseen lower-energy sector.

## Why averaging the constraints separately fails

Take two phases in a finite abstract spectral model. The two probes are orthogonal excited unit vectors, with step multipliers $3/4,1/4$ in the first phase and $1/4,3/4$ in the second. At $q=1/2$ the two violation functions interchange $1/64$ and $-9/64$. Both averaged violations are $-1/16$ for equal weights, even on all linear combinations of these two particular probes in the sense of a negative form. Each probe passes somewhere, yet the simultaneous minimum of their maximum is $1/64$. Neither phase passes. This does not violate the uniform transfer theorem, which tests the full local family.
