# Internal stress tests for the two implications

This is a second pass by the same research workflow. No independent referee verdict is claimed. Equation numbers refer to [the manuscript](proof.md).

## Try to falsify the tilted-sphere example

**Could a radial displacement term cancel the effect?** Compute by varying a normal graph at the central leaf, holding the ambient member of the family fixed for that variation. The linearized change of $H$ with speed $w$ is $-\Delta w+w\partial_t H_L$. This follows also by tracing the second form of $t=\epsilon w$, which to first order is the second form of the leaf evaluated at the graph minus $\epsilon\,\operatorname{Hess}w$. The variation of $P$ is $-2w\partial_t k$, as tilting enters via $z^2=1+O(\epsilon^2)$. On the plateau $H_L-2k=2a\epsilon^2/R$. Its radial derivative is already of order $\epsilon^2$. Its value at the central leaf also has no linear term in the parameter. Thus only $-\Delta_\gamma w$ remains at first order. Replacing $w$ by $h$ reverses the sign. Setting $\eta=0$ kills this contribution. For the degree-two test with $w=-h$, the derivative of $-D/(16\pi)$ is $6\eta/5$.

**Does the shape cost enter at first order?** Using the unmodified leaf metric would allow such a cost. The tensor subtracted in (6) is precisely the induced radial term, and division by $W(\epsilon w,x)$ removes the entire angular warp on the graph. The intrinsic shape cost is quadratic. The order of small parameters is essential.

**Could there be a hidden horizon?** Any compact embedded outer boundary has a point of maximal radial coordinate, including one not surrounding the center. The outward side there is the unbounded side. The derivative term from $K$ is not used in comparison, since the planes coincide. The strict leaf inequality excludes even a weakly outer trapped boundary.

## Try to falsify the optimized obstruction

**Check signs by direct restriction.** Choose an angular tangent and a second orthogonal tangent with radial component of square $1-z^2$. The two contributions to $P$ are $-k$ and $k(1-2z^2)$. The two contributions to the field trace are $fu/R$ and $f_t(1-z^2)+(fu/R)z^2$. Expanding gives (8). At $R=1$, $\lambda=0$, $z=1$ we recover $H=f=2a$, $P=-2a$, $D=0$. This rules out a misplaced factor of two in the square. The angular sectional curvature at infinity is positive. Dropping it would be wrong. Its factor $z^2$ gives (9) despite the weaker tilt coefficient.

**Could an enclosure be multiply folded?** A small unsigned tilt alone would allow layers with both orientations. The $H\ge0$ requirement excludes negative orientation on any region of appreciable area with $E_i\to0$. The compact flux bounds the area before passing to the limit. Oriented degree then counts total limiting area once. No conclusion of graphical convergence is needed.

**Could area diverge at infinity, vanish, or survive in a thin spike?** The exterior vector field estimate and diameter bound absorb the large-area term before use of intrinsic volume comparison. Gauss–Bonnet gives the positive lower area bound, even for spheres located away from the belt. Bishop–Gromov then excludes any excursion of fixed amplitude. The metrics in the sequence are fixed, with only $K$ changing. No unproved compactness of the test class enters.

**Is marginal degeneracy necessary?** At $\lambda=0$ the central leaf is degenerate. The contradiction is uniform as $\lambda\downarrow0$ with the shape already fixed. For each sufficiently small positive value there is a simple outer zero, strictly trapped leaves, and a gap even for a nonattained supremum. Interchanging shape and threshold limits could lose the polar distance obstruction. For a round shape the polar distance contradiction disappears, as required.

## Scope

The horizon is a surface on this slice. The test includes all smooth embedded spheres with the two stated curvature conditions. The proof does not cover a maximization over arbitrary immersions or an imposed boundary enclosing all matter. Neither example is a claim about event horizons. The separate rational checks test particular identities and sensitivities. The proof of the uniform gap is analytic.
