# Internal attempts to falsify the cutoff estimate

The labels and equation numbers refer to the [proof](proof.md). These are technical controls by the same research workflow. There is no independent referee verdict or project checker result here.

## 1. Counting when the period is only four

The simple claim that every second square outside the four translates uses at most one marked edge fails. At period four the two outward edges in the same plane can lie one step apart across the periodic boundary. A square then touches both. Their joint exponent in (4) is $2(5/12)=5/6$, still below one. The four translates with exponent one and the sixteen transverse first neighbors give the twenty full exterior factors. At the center the total logarithmic weight is at least $j\log(4t)+4j(5/4)\log t$. Division by $(4t^6)^m$ is therefore allowed even when the central label exceeds $m$.

[Geometry control](check_geometry.py) constructs the edge sets from their incidence relations on 1,536 choices of periods and central plane. It also enumerates both open slabs in unwrapped coordinates. The interior test concerns the 24 integration links. A full kinetic weight can touch a fixed boundary. A spatial half weight there must remain outside the set expanded in §3. The general count uses the coordinate argument in §3, independently of the finite tests.

## 2. What fails if the projection is dropped

For four fundamental factors, setting all four detours to the identity and varying only the central link gives $\chi_1^4$ without projection. Its constant coefficient is 2. With the projector the function is $\chi_4$ and this coefficient vanishes. A product of the four unprojected traces would invalidate $Q_e O=O$ in (7).

A separate construction of the normalization uses $D_j$ on the symmetric power of $\mathbb C^2$. For a Haar unit vector $v$ in $\mathbb C^2$ put $w(v)=\bigotimes_i v^{\otimes a_i}$. The span is the top irreducible by polarization. Schur's lemma and the trace give
```math
 P_m^{\rm top}=d_m\int |w(v)\rangle\langle w(v)|\,dv .
```
At each fixed $v$ the integral against the conjugate character of one factor is $1/d_{a_i}$ by matrix orthogonality. Multiplying the four integrals and then averaging $v$ gives $r$ in §4.2. The Haar norm squared of $f$ from this representation is $d_m^2\iint|\langle w(v),w(u)\rangle|^2\,du\,dv/\prod_i d_{a_i}=r$.

For $a_i=1$ the [projector control](check_projector.py) evaluates the function by symmetric permutations and by the unit-sphere formula. It compares them on three rotated product rules of $8^4$ points each. Because each quaternion occurs with degree at most two in the integrands for these two averages, matching moments through degree two suffices to integrate them exactly. Both the mixed average and squared norm give $5/16$. The separate 25-point rational matrix test is a check on the sign after subtracting that constant component. Positivity for general labels follows from the feature representation in §4.2.

## 3. Seam and orientation checks

The trace with a projection onto the trivial link block replaces the 13 original kinetic factors by $z^{13}$. The insertion in (8) has a projection on the input side only, so its output carries the square root of each nontrivial eigenvalue. Squaring costs one power of $s$, which cancels the $s$ on the right of (7). For a lower bound at zero, take the limit in the ratio of finite periodic integrals defining $J_p$. There is no division by zero.

After rotation five of the changed faces remain kinetic and the other eight are four matched pairs on the boundary slices. Each exceptional multiplier must contain a full ratio. Taking just the square root would leave an unaccounted half. The positivity argument uses the trace of the exceptional positive factor times a power of the unmodified positive transfer, even when its factors do not commute. It makes no positivity assumption on a general surface expansion. The power $e^{-420}$ is $e^{-13\cdot20}$ from the trivial-link replacement times $e^{-2\cdot80}$ from (9). The factors $z^{13}$ cancel exactly.

## 4. Ordered levels and transition

A direct comparison of diagonal matrix elements on retained states could lose the mixed block. In (14) the derivative is taken before restricting to any trial subspace. Sandwiching with two full powers on each side gives $\lambda^4$ on an entire eigenspace. Multiplying by 5 gives the derivative of the fifth power. The spatial insertion uses four steps and costs one additional factor $\lambda$ in the derivative. At a crossing the argument uses bounds on the entire cluster. Under the simultaneous cutoff no general monotonicity for excited levels is invoked.

[Arithmetic controls](check_threshold.py) enclose the character series and the logarithms in $d_*$ using rational bounds, check the balanced split for the factorial part at 40 small labels, and illustrate the size of the neglected terms. The logarithmic examples using floating point cannot certify a finite-volume spectrum. The sign at equality follows analytically from (16). With $B_*=\log\log E$ and $C_*=\log B_*$, $m^{1/6}C_*/B_*\to\infty$. Thus the negative correction at equality dominates the remainder in (5), even after the integer cutoff is applied.

Finally an exact retention test alone cannot establish a uniform gap. A positive two-dimensional matrix with entries $(1\pm e^{-1/L})/2$ on and off its diagonal respectively has top eigenvalue 1 and second eigenvalue $e^{-1/L}$. Keeping both vectors has zero loss at every $L$ while the relative gap tends to zero. This is a control on the logic only. It is not a Wilson-model counterexample.
