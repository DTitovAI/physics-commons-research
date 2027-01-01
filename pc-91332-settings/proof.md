# A sharp error plateau below fourteen settings in overlapping qubit tomography

## 1. Question and contribution

PC-91332 asks whether thirteen projective measurements on eleven qubits, with no auxiliary qubits, can together diagonalize all 528 Pauli strings of weights one and two. Each target must be read in a **single** assigned setting. The answer is **no**, and fourteen suffice. Huai-Ming Yu already proved this [2]. We take the finite exclusion in [2] as an input. We give a quantitative extension. If we insist on the same single-setting rule, exactly how well can we approximate all the readouts when there are too few settings?

Let $P$ range over those strings on $n$ qubits. A setting has effects $E_j$ summing to $I$. For each $P$, assign a setting and real scores $b_{Pj}$ on its outcomes. The observable actually read is $B_P=\sum_j b_{Pj} E_j$. We use the worst error in mean, with unlimited copies,

$$
\max_P\sup_{\rho}|\operatorname{tr}(\rho(B_P-P))|=\max_P\|B_P-P\|_\infty.
$$

The equality follows by taking a state on an extreme eigenvector. No combination of estimates across settings is allowed. No tolerance is inserted into the original definition of exact reading.

**Theorem.** Take at most $k$ settings and any integer $11\le n\le n_k$ in the following table.

| $k$ | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|
| $n_k$ | 11 | 13 | 18 | 24 | 34 |

The optimal worst errors, with $t\ge0$ the allowed magnitude of a score, are

| Measurement and scores | Minimax error | At $t=1$ |
|---|---|---|
| Projective on the given system, $\lvert b_{Pj}\rvert\le t$ | $\sqrt{1+u^2-\sqrt2\,u}$ with $u=\min(t,1/\sqrt2)$ | $1/\sqrt2$ |
| Projective on the given system, $b_{Pj}\in\{-t,t\}$ | $\sqrt{1+t^2-\sqrt2\,t}$ | $\sqrt{2-\sqrt2}$ |
| Arbitrary POVMs, $\lvert b_{Pj}\rvert\le t$ | $\max(0,1-t/\sqrt2)$ | $1-1/\sqrt2$ |

The third line concerns a separate measurement model. Its upper bound uses one shared random sign per shot within a setting, or one clean ancillary qubit. Moreover, in that model the best worst **single-shot variance** of an unbiased estimator is exactly 2. In the projective model even an arbitrarily small strictly positive visibility for every target, meaning $B_P=s_P P$ with all $s_P>0$, is impossible.

The table gives certified ranges, with no claim that an endpoint $n_k$ is largest possible. In particular, **on eleven qubits the optimal error is the same for nine through thirteen settings**, and drops to zero at fourteen for unit score budget. The contribution is the joint saturation over the whole target family. The local compatibility of two noisy orthogonal Pauli observables is classical [3].

## 2. The obstruction from exact reading

A family of strings is simultaneously diagonalizable precisely when its members commute pairwise. In a commuting family, two different axes on a shared site require another disagreement on a second shared site. Weight at most two forces the same two-site support. Any further member touching either site disagrees there with at least one of the first two, so it has exactly that support. The letters on this pair give a partial permutation, extendible to a Bell triple. All remaining sites with only one axis are measured locally. This proves the finite reduction of [1,2] in both directions, since the three operators of a Bell triple commute and have a common eigenbasis.

Use Theorem 1 of [2], excluding thirteen such rows on eleven sites. A partition of the targets into at most thirteen commuting families on $n\ge11$ sites would restrict to one on eleven by keeping just the strings supported there. Thus **any assignment** to our settings places two anticommuting strings $P,Q$ in one setting, even if its basis is entangled or its measurement generalized.

For completeness, the known fourteen-row witness [1,2] uses a twelve-row ternary covering array on seven columns, listed as the baseline in the accompanying checker. Assign the same column to both members of each of seven disjoint pairs. On distinct columns all nine combinations occur. Within each pair the three equal-axis products occur, and two additional Bell rows using the two cyclic shifts supply the missing six. Single-site targets are already covered. Keep the first eleven sites, replacing a broken Bell pair by a local readout on its surviving site. This settles the original question using the cited lower bound. The exclusion is the only imported computational theorem needed below. A local replay of the linked verifier of [2] passed all 41 checks, including the eleven-site exclusion. This repeats the original implementation.

## 3. Lower bounds valid for arbitrary bases

Write $\tau=\operatorname{tr}/2^n$ and $\|D\|_2^2=\tau(D^*D)$. For any state $\omega$, $p=\omega(P)$ and $q=\omega(Q)$ obey $p^2+q^2\le1$ because $(aP+bQ)^2=(a^2+b^2)I$. In a projective setting refine the projectors to a common basis. Let $p_j,q_j$ be the two diagonals there and $b_j,c_j$ the scores for observables $B,C$. Put $s^2=(\|B\|_2^2+\|C\|_2^2)/2$. With the uniform mean over basis indices,

$$
\tau(PB+QC)=\mathbb E_j(p_j b_j+q_j c_j)\le\sqrt2\,s.
$$

Hence the larger squared operator error is at least the average squared normalized Hilbert-Schmidt error, bounded below by $1+s^2-\sqrt2\,s$. Minimize for $0\le s\le t$, or take $s=t$ for the two-valued deterministic scores. These bounds apply also to normalized Schatten norms of orders at least two. The positive visibility assertion follows directly from simultaneous diagonalization.

For arbitrary effects instead use weights $\tau(E_j)$ and states $E_j/\operatorname{tr}E_j$, omitting zero effects. The same Cauchy inequality now uses $s^2=\sum_j\tau(E_j)(b_j^2+c_j^2)/2$. If both operator errors are at most $e$, trace duality gives $2(1-e)\le\tau(PB+QC)\le\sqrt2\,t$. This proves the last bound, also for normalized trace norm or any larger normalized Schatten norm. For unbiased scores use $2\le\sqrt2\,s$. In the maximally mixed state the target means vanish, so the average single-shot variance is $s^2\ge2$. These arguments allow integrals over an outcome space by using the normalized trace measure.

## 4. A common construction

Use a rectangular array. An uppercase letter specifies that axis exactly. A lowercase letter specifies the other two axes, e.g. x allows Y and Z. For every target require a row offering each of its axes, with **at most one lowercase symbol on its support**. Fix one such row for each target before taking any data. The five arrays below meet these conditions by finite inspection. They were obtained by searching for witnesses. Neither optimality of the arrays nor exhaustive search is used. Removing columns preserves all requirements. The accompanying check enumerates every target, including singles.

For a projective row, measure locally along each exact axis or along the positive bisector $(A+D)/\sqrt2$ of the two available axes. Multiply the signs on the target sites. With one bisector the parity observable is $(P+R)/\sqrt2$, where $R$ changes exactly that axis, hence anticommutes with $P$. Multiplying the parity by $u$ gives

$$
\left(\frac{u}{\sqrt2}(P+R)-P\right)^2=(1+u^2-\sqrt2\,u)I .
$$

On an all-exact support simply multiply the parity by the same $u$, giving smaller or equal error $|1-u|$. Taking $u=t$ for scores of fixed magnitude proves the second line as well. The scalar squares give equality also in the stated Schatten variants.

For a generalized row, draw **one** fair sign $\sigma$ for the entire row. Order the available axes alphabetically at each lowercase site and use $(A+\sigma D)/\sqrt2$. Include $\sigma$ in the outcome. For a target using $A$ keep the parity, and for $D$ multiply it by $\sigma$. The average observable is $P/\sqrt2$ since there is only one mixed site on that support. Multiply this score by $\min(t,\sqrt2)$, and on all-exact supports use $\min(t,1)$. This attains the last bound. At $t=\sqrt2$ all scores are unbiased and all second moments are at most 2. A qubit prepared in $|+\rangle$ controlling the two product bases and then read in the computational basis realizes the same POVM. Counting the two branches as one setting is exclusive to the generalized model. The projective construction above uses no random branch.

Each array can also be stacked on $m$ coordinates. Assign distinct words of length $m$ over its column set to the sites. In each block use the column given by that coordinate. Every two words differ somewhere. This gives the same upper guarantees for up to $n_k^m$ sites in $km$ settings, without asserting sharpness beyond the table.

## 5. Witnesses

**9 rows on 11 sites**

    yZxYYYZxYYX
    YZzXzzYXXxY
    ZXzxXXXxyYY
    ZYYYZZYxyxZ
    yzZXyZxXYXY
    XYXXXYyxZZy
    YZXxxZXXxXy
    YzZZYXyxxZZ
    XXxZZzxxXXX

**10 rows on 13 sites**

    zXYXZZxYxxYZx
    yzXZyYzXXxZYY
    yYyzXXYYZxyXX
    xxXxzYZyYXYZX
    XyZzYxyXYxXXZ
    zZZyxXYZYXZxx
    YYYZxxXxZXXXx
    ZXxYyyXZXxYzX
    ZyXXYxXYXXXxx
    YZYYXyZXyxZYx

**11 rows on 18 sites**

    XZYxxYyXYzZYYzxYYy
    zXZXZyYzzZZYxzXXzY
    ZYzXXzYyZzYzZZxxxX
    yyyYZYZZZzZyzZXyZZ
    ZzyZZZXyyzYZYYZXXy
    XYyYYxYYxZzxyYyZYx
    zZyzYXZyXzYXXyyZYX
    YXYZzXXYzZXXYxXxZz
    YXXzZxXyxzXYyXxYZY
    ZZYZzZxxYZzyyyYXXY
    zYZzXzZYXzyZyzYxXZ

**12 rows on 24 sites**

    XyyYXYzzyzXYzYZZyxzZZYYZ
    YYyYZXXZYXzXzyZXzZyyyyZy
    ZYxyXyYXZXxYXyzyzYZZYXZY
    ZXZxzZYxxZzZzXXZzxXXYZXx
    YZyZzxxxXzYyYZYXzXZXXxYx
    YzYxZyXXxxxzZYzyZXZyZyXz
    ZZXzYxzYxYZZyzYYzZzyXXYx
    zzxxyYZYYXxZyXZYXXYYxYyY
    XZXXyxZyxZxYYYXzzYYyzZyX
    XyYZYXZXXyyxzZYxZxyYXXyX
    xXyXZXzxXYZXZyXyZYYYYxxX
    yYYXzxZZyxXXZxZYYXyYZYYx

**13 rows on 34 sites**

    xXZxxZZXXZXXZxYXzzyyZXZYxZZXYZyXxX
    XYXxZXXXZxZXxZzYxZzXyyxyXZXZZYxyYY
    zYxZzZzYXZyyzzXZxXXZyZZyZzYXZxxZXz
    yZYxYYzzYxxyXZZYZyYYYYXzyXXyYZxXXX
    yxXXyyxYzxXxXXZXzZyYYzYyzyZXXxXYZY
    YYYZZYZZzYxxxYXXZYZxZzXXxzZZZzzZyY
    ZxXyZYYZXyYyyYZZXXXyYYxxyZzzZXXYzZ
    XzZXXZzyZXZYxzXXyZYYXyxYzXzYYyzXXx
    zZyyXYZzxXYXZyZZxZYZyyYZxYXYXXYyZX
    zXxXxzYzZXXZXXYZxYZzyYXXxzyzxYxYYZ
    xyXzzXyyZXyZxZZYXzZxYyXxXYYZYZXZZZ
    ZZxYXZYYYYxYYyzxXzXyYzyzYZzZXYxYYy
    xXxYYXXZzxzYYzYYYxYXXZYZxzxYXXZxyz

## References

1. [PC-91332 and the original construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/12329). [Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91332).
2. Huai-Ming Yu, [submission 13486](https://github.com/OpenRSI-Foundation/physics-commons/issues/13486), [proof, Theorems 1 and 2](https://github.com/hmyuuu/OP/blob/fa543ba81387c2d36a5cc54ab74843d08916111d/problems/pc-091332-11qubit-overlapping-bell-tomography/proof.md), [fixed verifier including CA12_7](https://github.com/hmyuuu/OP/blob/fa543ba81387c2d36a5cc54ab74843d08916111d/problems/pc-091332-11qubit-overlapping-bell-tomography/verify_all.py). The accompanying short check verifies our witnesses and the known upper construction. It does not implement the exclusion.
3. P. Busch and T. Heinosaari, [Approximate joint measurements of qubit observables](https://arxiv.org/abs/0706.1415).
4. K. Hansenne et al., [Optimal Overlapping Tomography](https://arxiv.org/abs/2408.05730), for overlapping measurement design. The optimization here requires one setting per target.
