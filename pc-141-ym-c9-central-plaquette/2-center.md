# 2. A joint bound from the faces of a central cube

Continue [section 1](1-cuts.md) in a free cube. Work on the three-dimensional unit cell in directions $1,2,3$ at the origin. All variables below are in the frame at the origin. Denote the scaled fields of the positively cycled loops by
$$
 X=F_{12}(0),\qquad Y=F_{23}(0),\qquad Z=F_{31}(0).
$$
Start an $ij$ loop with a positive $i$ step, then a positive $j$ step, then the two negative steps in the same order. Reversing $i,j$ changes the field sign exactly. A prime means the opposite face, based one step farther along the missing axis, conjugated back along that step.

Put $\epsilon=b^{-1/2}$. We have
$$
               X+Y+Z=X'+Y'+Z'+O_{L^2}(\epsilon). \tag{5}
$$
For detail, set a spanning tree of unit-cell links to identity using ordered paths (coordinates in increasing order). A residual link is the loop formed by two such paths and one step. Sorting the appended step into order uses at most two adjacent swaps, each costing the norm of a conjugated face defect. All these faces satisfy (1), so all such links differ from identity by $O_{L^q}(\epsilon)$ for each fixed finite $q$. Linearize the six link products. To first order they are ordinary oriented sums of link defects with a minus sign for inverse traversal, since $U^\dagger-I=-(U-I)+O(|U-I|^2)$. Opposite-face differences add to zero edge by edge. The three radial edges belong to this tree. Products with two or more defects cost $O_{L^2}(\epsilon^2)$ before scaling by $\sqrt b$. This proves (5).

By permutation symmetry on these three axes, the near variances equal $v$, the far variances $w$, the distinct near inner products $-a$, the distinct far inner products $-d$, the opposite inner products $c$ and all other near-far inner products $t$. Each permutation supplies the same parity sign to both fields in the product. Pair (5) with $X$ and $X'$ to get
$$
 v-2a=c+2t+O(\epsilon),\qquad w-2d=c+2t+O(\epsilon). \tag{6}
$$

Use $\theta=(12)$, the first side being $x_1\ge x_2$. Both $Z$ and $Y'$ are first-side fields, including the transport edge of $Y'$. Write $[A]$ for the vector obtained by inserting the components $\operatorname{Tr}(B_a A)$ into the undifferentiated feature integral. Then
$$
 \langle[A],[D]\rangle=(A,\theta D),\qquad
 \langle W_p,[A]\rangle=-(F_p,\theta A)=(F_p,A)
$$
for $p=X,X'$ in the second formula, identifying a face by its field. Indeed the first derivative of the crossing weight divided by itself is $-\operatorname{Tr}(B_a F_p)$, and $\theta F_p=-F_p$. For the two different crossings the mixed derivative pairs a first-argument derivative with a second-argument derivative, so $\langle W_X,W_{X'}\rangle=-c$. Transport of $X'$ uses the third-axis edge, on the fixed plane.

Since $\theta Z=-Y$ and $\theta Y'=-Z'$, the Gram matrix of $(W_X,W_{X'},[Z],[Y'])$ is the following matrix with the first two diagonal entries reduced by $1-\mu_X$ and $1-\mu_{X'}$, respectively. Thus
$$
 M=\begin{pmatrix}
 1-v&-c&-a&t\\
 -c&1-w&t&-d\\
 -a&t&a&-c\\
 t&-d&-c&d
 \end{pmatrix}\succeq0. \tag{7}
$$
To use the fourth axis set $Z_4=F_{41}(0)$. The reflected cross term of $[Z]$ and $[Z_4]$ vanishes. It is a pairing of the faces $31$ and $42$, so interchanging axes 1 and 3 negates exactly one. The squared norm of $W_X+[Z]+[Z_4]$ is $\mu_X-v-2a$. Therefore
$$
                          1-v-2a\ge0. \tag{8}
$$

Let $Q(i,j,k,l)$ be the quadratic form of (7). Substituting (6) gives the following certificate, with all coefficients fixed:
$$
\begin{aligned}
 0&\le 7 Q(1,-2,2,-2)+90 Q(0,-1,2,1)+3 Q(2,-1,2,-2)\\
 &\qquad+535(1-v-2a)\\
 &=675-915v+O(\epsilon).
\end{aligned}
$$
In particular
$$
                     v\le 45/61+O(\epsilon). \tag{9}
$$
The check in [certificate.py](certificate.py) retains the two residuals separately. No optimality for this certificate is claimed.

This calculation couples the central plaquette to its neighbors without replacing any central average by a spatial average. It uses a reflection of the entire free cube. It does not hold by the same argument for arbitrary forced exterior links.
