# Independent derivations and limits of the internal checks

### Testing the graph argument

Reflect an incircle in a vertex instead of in a side. At a point on a ray making angle $v$ with the vertex, the hyperboloid inner product with the reflected center is
$$
 (2C^2-1)\cosh s-2C\sqrt{C^2-1}\sinh s\cos v.
$$
With $\cos v\ge C/\sqrt{C^2+1}$ this reproduces the bound for $F$. At $p=8$ the simpler estimate $C/(C+1)$ alone would allow tangency to one of the two nearest side-neighbors. The factor $C/\sqrt{C^2+1}<1$ in the exact threshold rules that out. An edge in the planar graph always means strict overlap of two interiors from different configurations. Including tangent edges would invalidate its planarity proof.

At $p=7$ take the ray to a vertex and $s=1/2$. Then $\cos(3a)<\tanh(s/2)/\tanh(2r)<\cos a$ and $2r+s<2R$. The nearest two side-neighbors count, the third does not, and no opposite site can help. This is a control on the four-site argument, not a rearrangement. The proof makes no assertion about solidity at $p=7$.

A literal equality of the configurations after one deletion would be false. A disk can fill the vacant site and leave its own site empty. The graph argument only excludes a final center off the original set in that case. Face transitivity handles the remaining possibility. The graph alone gives no conclusion for two deletions.

### Testing the covering argument

1. A retained disk can contain a missing face's vertex. The proof uses a sequence of points private to the missing disk among the old disks. At valence five the nearest ray has angle $2\pi/5$ and the derivative at zero displacement of the adjacent distance cosine is strictly negative, so the argument would fail.
2. In the two-site bound one must use the same sign before replacing $(u_i-u_j)^2$ by $u_i^2+u_j^2$. With arbitrary signs that replacement is false. An alternative expression for the same-side bound follows directly by subtracting the two distance equations from the pair equation. It gives $\cosh d_{ij}=D_i/t_j+D_j/t_i-(1+u_i u_j)/(t_i t_j)$. Hence both heights are below 18 for any same-side pair. Then $|u_i|\ge|u_j|$ implies $2B t_i t_j\le(4B-2)t_i-1+t_j^2$, a contradiction.
3. A pair of high sites can straddle the vertical. For them only (3) is needed. At least one has $D_i\ge B/2$. Even at equality the angle polynomial is strictly positive. Two far high sites therefore cost one unrestricted far term and at most two more directions. Equal height ratios $T$ are counted in the high group. At distance $r$ a center belongs to the far group.
4. The convexity bound combines distinct sites at distances summing to at least $2r$. A near site that is itself high is never paired with itself. The angular union in the other direction handles arbitrarily many new centers, including coincident ones and copies of retained disks.
5. The sign at 48 in the coarse final inequality is strict. The same inequality fails to exclude 47. It gives no example at 47 or below.

The proof is analytic. [Scalar checks and sample tests](check.py) use rational bounds for the global constants and ordinary floating point for a separate sample of positions. Their [output](checks.txt) is an internal calculation. No exhaustive search over relocations, external review or project checker verdict is claimed.
