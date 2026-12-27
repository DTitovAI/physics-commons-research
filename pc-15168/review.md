# Internal scope and adversarial checks

## What must be falsified

PC-15168 quantifies over all vertex-transitive edge-to-edge tilings of the hyperbolic plane by regular geodesic polygons with at least four faces at every vertex. It asks the packing question and the covering question separately. Each assertion would require a finite rearrangement producing a noncongruent configuration. A regular $\{p,4\}$ has exactly four faces at every vertex, for odd and even $p$. The argument excludes **every** nontrivial final center multiset in each arrangement. The two counterexamples may use the same tiling. No defect-size bound, infinitesimal motion assumption or periodicity of the changes occurs.

## Independent derivation of the counting lemma

Here is a polar-coordinate check without the horizontal interval subdivision used in the proof. Use its notation and take any two distinct members above the base point (including equal height). Write $0\le s_1\le s_2\le 2R$ for their distances from it.

* For $s_2\le 2R-\log 16$, at most one member is possible. Indeed, if $s_1>0$, the angle $\omega$ between the rays is at most $4e^{-s_1/2}$ by (3). Hence
$$
 \cosh d_{12}
 =\cosh(s_2-s_1)+2\sinh s_1\sinh s_2\sin^2(\omega/2)
 \le e^{s_2-s_1}+2e^{s_2}
 \le 3L^2/16<L^2/4 .
$$
If $s_1=0$ use $d_{12}=s_2$ directly.
* All remaining members lie in an arc of directions of length at most $16/L$ by (3). For two of these, $s_2-s_1\le\log16$. The same distance identity gives
$$
 L^2/4 \le \cosh d_{12}\le\cosh(\log16)+L^4\omega^2/8 .
$$
Since $\cosh(\log16)<L^2/8$, the angular separation is at least $1/L$. This permits at most 17 members in the arc.

Thus the bound 18 is recovered. Both derivations include the limits of the stated distance and height ranges.

## Attempts to break the two counts

1. **Neighbor chosen on the boundary.** A new packing center may lie on a tile edge or vertex. Every incident choice gives $s\le R$. The strict threshold in §3 keeps all counted distances strictly below $2r$ at $s=R$ too. Equality of the final permitted distances to $2r$ causes no error.
2. **Zero displacement or permutation.** Cancel common positions first. Otherwise a point at the original center would invalidate the division by $\sinh s$ and the covering angle estimate. The number of canceled disks on the two sides is equal. The covering count works for a multiset of remaining new disks.
3. **Shared vertices.** A vertex covered by three retained disks need not be covered by a new disk just because the fourth was removed. The proof uses an approaching sequence of private points. The two adjacent rays at exactly $\pi/2$ give a strictly positive distance excess for every positive step. With a smaller angle, for example $2\pi/5$, one would instead have a negative first derivative of distance at zero. This is why this argument is restricted to four-valent regular tilings.
4. **High multiplicity.** There is no bound on the number of new covering centers near any old center. For the near case one counts old centers per new disk. For the last group one counts vertex directions per old center, taking the union of all the upward cones. A single vertex incident to several missing faces gives several ordered requirements throughout both counts.
5. **Unbounded size of the change.** Every upper and lower bound is linear in the number of uncanceled disks, with no uncontrolled error per connected component. The original tiling is locally finite and only the new finite union has to be closed in the vertex limit.

## Scope of computation

The supplied Python script checks rational inequalities using $3<\pi<22/7$ and tests six sample geometries. Its five-valent control changes the angle in the perpendicular-ray argument. The script does not test all possible rearrangements. The proof excludes them analytically. This is an internal check, with no claim of external verification.

