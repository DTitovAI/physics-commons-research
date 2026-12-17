# An isotropic version with a fixed square reference lattice

The construction can be made invariant in law under planar rotations. In particular a deterministic cap on all distances still works. The assertion of rotational symmetry is about the point process. Its reference lattice in the matching stays axis aligned. We do not claim translation ergodicity after averaging over a global angle.

Rotate the jointly stationary sample by a uniform independent angle. Conditional on the angle, joint translation stationarity persists. A disk around the origin is unchanged as a set by the rotation. Applying the same rotation to the two coupled samples preserves the count difference and the entire exterior agreement there. Optional mixing with a reflection gives invariance under all orthogonal maps. A reflection about a coordinate axis preserves the square lattice.

To restore the axis-aligned matching, reduce the angle modulo right angles to $|\theta|\le\pi/4$. A rotation matrix is the product
$$
 R_\theta=H(-\tan(\theta/2))\,V(\sin\theta)\,H(-\tan(\theta/2)),
\quad
 H(a)=\begin{pmatrix}1&a\\0&1\end{pmatrix},\quad V(a)=H(a)^t.
$$
Start from the identity basis and multiply on the right successively by these three matrices. Each change retains one basis vector $e$ and replaces the other $f$ by $f+a e$. The parallel rows are at spacing $1/|e|$. Pair the rows of the two shifted grids by nearest normal coordinate, and within each pair match by nearest tangential coordinate. Resolve ties in the positive direction of a fixed oriented coordinate. Each of these maps on equal-spacing progressions is a bijection. The combined step costs at most $(|e|+1/|e|)/2$. In the successive steps the retained vectors have lengths $1,\sqrt{1+\tan^2(\theta/2)},1$, so the sum of costs is below four.

Give the initial and intermediate grids independent uniform shifts on their respective fundamental tori, independent of the rotated sample conditional on the angle. The last grid is the rotated source lattice already present. All matching rules commute with common translations. Composition supplies the required jointly stationary matching to the *unrotated* unit lattice. Thus the bound 72 in [Theorem 1](construction.md) can be replaced by 76 in this version. The same composition preserves finite mean square cost for the other construction. To see this, stationary relabeling does not change expected total marked mass per unit area. Indeed sum expectations from a unit cell to all integer translates and reverse the offsets by stationarity, marking each matched intermediate site by the nonnegative final squared step. Then use $(a+b)^2\le2a^2+2b^2$.

All bounds and exterior couplings survive this operation. Even revealing the global angle together with the exterior cannot restore the missing count.
