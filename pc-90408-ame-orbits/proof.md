# Isolated orbits and continuous families of absolutely maximally entangled states

Denis Titov · Independent researcher · [Physics Commons PC-90408](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90408)

## 1. Scope

The [T5 question of Rajchel-Mieldzioć et al.](https://arxiv.org/abs/2508.04777) concerns the **full** set of pure states with all marginals of size at most $k=\lfloor N/2\rfloor$ maximally mixed. Write AME for this condition and LU for local unitaries, with the parties labeled. Phase is included in LU.

**Partial answer.** The full quotient has continuum cardinality for six and seven parties in **every** local dimension $d\ge4$, and also for nine qutrits. This includes the $(6,6),(7,4),(7,5)$ entries left with only a lower bound of one in [Ramadas and Lakshminarayan, Table 1](https://arxiv.org/abs/2411.04096). At $(6,6)$ we obtain a 40-real-parameter patch with only finite identifications. The linearized dimension there is substantially larger.

For $(7,3)$ we obtain **240 isolated labeled LU classes** represented by stabilizer states. They are isolated even with respect to all pure AMEs. The [qutrit argument](qutrits.md) gives a quantitative bound on the overlap of any other AME with any such orbit. Exhaustion of the stabilizer sector uses Danielsen's additive-code classification. The lower bound of 240, the separations and the isolation tests do not require exhaustiveness of that classification. For $(6,3)$ the parallel bound applies to the six isolated stabilizer classes already identified by [Lee Miller, Section 11](https://www.lee-miller.com/qutrits).

For these two qutrit cases a positive answer at the given parameters is now equivalent to ruling out **an arc of pairwise LU-inequivalent nonstabilizer states**. Here nonstabilizer means having no LU-equivalent stabilizer representative. The arc, if present, must stay outside the explicit neighborhoods in [qutrits.md](qutrits.md). Indeed the two quotients already have more than one point. The AME equations, the unitary group and the equivalence relation are real semialgebraic. One can select the lexicographic minimum of each compact orbit in real and imaginary coordinates. Its graph is semialgebraic by real quantifier elimination. An infinite semialgebraic set contains a nonconstant injective semialgebraic arc by cell decomposition, even after deleting finitely many points. We do not exclude these arcs. We also do not decide T5 at arbitrary larger party counts.

The [families](families.md), [exact finite checks](check.py) and [literature comparison](review.md) form part of the argument.

## 2. A local dimension test

Take $k\ge2$. On the normalized state sphere use the real inner product. The tangent to the LU orbit consists of the phase and the vectors $iH_j\psi$ with traceless one-site Hermitian $H_j$. Because two-site marginals are maximally mixed, the sites give mutually orthogonal real subspaces, also orthogonal to phase. Each site contributes $d^2-1$ dimensions by the one-site marginal. Thus the orbit dimension is $1+N(d^2-1)$.

If a smooth patch of AMEs of dimension $m$ has differential independent modulo these tangents at a point, a smaller compact parameter ball with interior has only finitely many representatives of each LU class. To see this, multiply the patch by the compact effective local unitary group (quotient by the central tuples with product one). The differential on the product is injective at the identity and base point, hence at all group elements there by equivariance, and throughout a smaller product by openness and compactness. An immersion has isolated fibers locally by the constant rank theorem. On a closed sub-ball the fibers are compact and discrete, hence finite. For $m\ge1$ this proves continuum cardinality, since the ambient space has at most that size. This argument does not assert that the quotient is smooth at the base point.

## 3. An exact tangent test for graph states

Use a field $K=\mathbb F_q$ of characteristic $p$ and $\chi(t)=\exp(2\pi i\operatorname{Tr}_{K/\mathbb F_p}(t)/p)$. Let $\Gamma$ be symmetric with zero diagonal and put
$$
 Q(x)=\sum_{i<j}\Gamma_{ij}x_ix_j,\qquad
 \psi=q^{-N/2}\sum_x\chi(Q(x))|x\rangle.
$$
The state is AME exactly when every matrix $\Gamma_{S^c,S}$ for $|S|=k$ has column rank $k$. Indeed an off-diagonal entry of the reduction vanishes by character orthogonality unless the difference of the two labels belongs to its kernel. This is the usual graph-state cut test, cf. [Helwig](https://arxiv.org/abs/1306.2879).

Write $X(a)|x\rangle=|x+a\rangle$, $Z(b)|x\rangle=\chi(b\cdot x)|x\rangle$ and $E=X(a)Z(b)$. Its weight counts sites with $(a_i,b_i)\ne0$. These operators form an orthogonal basis of matrices. For $c=b-\Gamma a$, call $c$ the syndrome of $E$. With $|t\rangle_G=Z(t)\psi$ we have an orthonormal basis and
$$
 E|t\rangle_G=\lambda_E\chi(-a\cdot t)|t+c\rangle_G,\qquad
 \lambda_E=\chi(Q(a)-a\cdot b).
$$
Thus the small-marginal conditions are equivalent to zero expectation of every nonidentity Pauli basis operator of weight at most $k$. For a graph AME no such operator has zero syndrome.

For each $c\ne0$ collect the set
$$
 D_c=\{\chi(a\cdot c): b-\Gamma a=c,\ \operatorname{wt}(a,b)\le k\}.
$$
An infinitesimal variation $v=\sum z_t|t\rangle_G$ in the kernel of the linearized equations satisfies precisely
$$
 \Re z_0=0,\qquad \overline{z_c}+\xi z_{-c}=0\quad(\xi\in D_c). \tag{1}
$$
This follows by differentiating the expectation and dividing by $\lambda_E$. The sets for opposite syndromes agree. Empty sets impose no restriction, singletons give one real degree of freedom per syndrome when counted over the pair, and two different values force both coefficients to vanish. For $c=-c$ a singleton leaves one real line. Each weight-one syndrome occurs for only one one-site error because two distinct errors would give a nonidentity zero syndrome of weight at most two. These syndromes, together with phase, already account for the whole local tangent by Section 2.

**Dichotomy at a graph AME.** An essential infinitesimal direction exists if and only if an actual nonlocal AME curve passes through the state, in the following precise sense. If the kernel consists of local directions, the orbit is isolated. Otherwise the state lies on a smooth AME curve transverse to the local orbit. In fact the kernel is spanned by velocities of exact curves. This last statement does not integrate every sum of velocities in one common family.

For isolation, restrict the equations to a local transverse slice on the sphere. An injective derivative gives an isolated zero there by selecting a nonsingular minor. Equivalently, align a sequence of nearby states optimally by LU, normalize the differences and pass to a unit tangent perpendicular to the orbit, a contradiction.

For the other direction take a surviving syndrome outside the one-site list.

* If $D_c$ is empty, then $D_{jc}$ is empty for every $j\in\mathbb F_p^\times$ by scaling. In particular **every** unit vector in the span of $|jc\rangle_G$ for $j\in\mathbb F_p$ is AME. All small errors have zero compression by the shift formula. This gives the two real directions at each such complex coordinate.
* If $D_c$ is a singleton, choose one low-weight lift $E$ with syndrome $c$. Every other such lift commutes with $E$. Indeed the commutator phase is $\chi(\pm(a-a')\cdot c)$ by symmetry of $\Gamma$. More generally a low-weight error $T$ of syndrome $jc$, $j\in\mathbb F_p^\times$, commutes with $E$ by scaling its labels by $j^{-1}$. Any unitary polynomial $U$ in $E$ therefore preserves AME on $\psi$. For these errors the expectation stays zero by commutation. For any remaining nonidentity small error each term of $U^*TU$ has nonzero syndrome. This uses $E^p$ scalar. The Hermitian real and imaginary parts of $E$ generate via exponentiation the two real velocities for a distinct pair $c,-c$, since $E\psi$ and $E^*\psi$ occupy different coordinates. For $p=2$ rephase $E$ to a Hermitian involution, giving the one real velocity.

This proves the dichotomy. The criterion applies also after any local basis change. The necessary distinction between individual curves and a simultaneous patch is used in [the six-level example](families.md).

## 4. Several commuting phase variables

The constructions for four and five levels use a small additional test. Let $H$ be an additive subgroup of labels and let $U$ be any unitary in the algebra spanned by the diagonal $Z(h)$, $h\in H$. For all errors of weight at most $k$ test
$$
 c=b-\Gamma a\in H\quad\Longrightarrow\quad
 \operatorname{Tr}_{K/\mathbb F_p}(a\cdot h)=0\quad\text{for all }h\in H. \tag{2}
$$
Then every $U\psi$ is AME. Errors with syndrome in $H$ commute with $U$, and all other conjugated errors still have no term of syndrome zero. If $H$ contains no nonzero one-site syndrome, the real dimension modulo local tangent is $|H|-1$: the Hermitian part of the algebra has real dimension $|H|$, its action on $\psi$ is injective by the graph basis, and only the identity contributes to the local tangent. Exponentiating the traceless part and applying Section 2 proves the assertion for a genuine patch.
