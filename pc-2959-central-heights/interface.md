# Exclusion of coexistence by a finite-box count

We finish `4 of [proof.md](proof.md). Use the even interval and the definitions of $A_+,B_-$ there. This argument needs periodicity only in its final density step.

Let $K$ be the union of all infinite components of the induced graph on $A\cup B_-$. Let $W$ be the union of infinite nearest-neighbour components of the complement of $K$ in the full lattice. If an infinite $A_+$ cluster and an infinite $B_-$ cluster both exist, then both $K$ and $W$ are nonempty. Indeed the distance-two paths of $A_+$ and their intermediate sites avoid $K$. A component of $W$ can be adjacent only to $K$ outside itself. Each edge from $W$ to its complement has inner endpoint in $B$ of height 1 and outer endpoint in $A$ of height 0. To see this, an adjacent negative $B$ or a neighbour of an infinite connected negative network on the $A$ side would be reachable in $K$. More explicitly, a $B$ in $K$ has every neighbour in $K$, while a $B$ outside $K$ neighbouring $K$ must be positive. The exterior $A$ has a negative neighbour in $K$. Thus the edge values are forced. Every $A$ in $W$ has its full neighbourhood in $W$, and each $B$ of $W$ neighbours such an $A$.

## Finite cut geometry

Write $Q_n=[-n,n]^d$. Retain $A\cap W\cap Q_n$ and **all** their neighbours. Let $D_1,\ldots,D_k$ be the components of this finite union. Each is an odd region as in [cuts.md](cuts.md).

Indeed, a site outside $W$ has a path to infinity avoiding $W$, through $K$ if it is in a finite complementary component of $K$. A discarded $A$ of $W$ is outside the box and has an outward ray avoiding the retained union. A discarded $B$ of $W$ has a discarded $A$ neighbour of $W$. Thus the union has connected complement, since it is finite and the lattice is one-ended. Every component has connected complement individually. Each component contains an $A$ site in the width-two inner collar of $Q_n$, by following its original infinite component out of the box in steps of two on $A$. In particular $k=O_d(n^{d-1})$. The sum $L$ of the cut sizes includes every $W$ crossing in $Q_{n-3}$. At distance at least three from the box boundary the retained set agrees with $W$.

## Encoding without boundary conditions on the output

Apply the geometric descriptions and directions of `2 of [cuts.md](cuts.md) to the $D_i$, sorted by their chosen collar anchors. Their cut edges in the collar need not have the forced heights. Use only the **geometric** part of that construction there. Write $s$ for the sum of the geometrically prescribed slot counts. We have $s\ge L/(4d^{5/4})$.

Keep as side information the original heights and the two membership indicators for $K,W$ in the collar $Q_{n+2}\setminus Q_{n-8}$, together with the anchors and the number of regions. This costs $O_d(n^{d-1}\log(n+2))$ bits including delimiters. Store the descriptions of the regions in at most $s/4$ additional bits. For the output use the free box $Q_{n-5}$. Inside it perform the shift with reflection for each region, with arbitrary slot signs only at prescribed slots in this box. Leave the remaining sites unchanged. All local legality and slot arguments apply there since even the neighbours and their shifts are away from the truncation. At most $C_d n^{d-1}$ geometric slots are lost. The output is admissible in its own box. No gluing across its edge is needed.

To decode, use the masked signs in $Q_{n-5}$ and start from the recorded $K$ sites on its boundary. Reach all sites connected to these seeds along $A$ and negative $B$. The result is precisely the restriction of $K$. Every site of $K$ has such a path up to first exit, all values on $K$ are unchanged and all masks are inside $W$. No path can enter $W$ since its inner boundary reads vacant. The finite components outside $K$ and $W$ are unchanged, and could not originally be reached in that graph. Now in the complementary full graph explore from the recorded boundary sites of $W$, to obtain exactly $W$ inside the box. Paths in infinite components again reach the boundary, and finite components cannot be reached. Together with the collar this determines the retained union, its components, their directions and slots. The inverse shift recovers all original heights in $Q_{n-8}$, and the collar supplies the rest of $Q_n$. All effective slot signs can also be read.

## Density

Fix $d$ large enough for (2) of the cut estimate, then fix $\delta>0$. Count input patterns on $Q_n$ which extend to a configuration with at least $\delta |Q_n|$ crossings inside $Q_{n-3}$. For each such input choose one witness to define all its side information. Grouping by integer $s$ and using the injection with the extra slot signs, their number is bounded by
$$
 N_I(2n+1)\,2^{O_d(n^{d-1}\log(n+2))}
 \sum_{s\ge\delta|Q_n|/(4d^{5/4})}2^{1-3s/4}.
$$
Here the number of free outputs on the smaller box is bounded by the free count on $Q_n$ by extension. By `1 of the main proof, uniformly over fixed exteriors the total number of admissible fillings is $N_I(2n+1)2^{-o(n^d)}$. Consequently the probability of the stated event tends to zero under every Gibbs law. This argument bounds even the cylinder event that *some* extension witnesses the crossings.

The expected crossing count divided by volume therefore tends to zero by boundedness at fixed $d$. Under a periodic law any edge of positive crossing probability would give a positive limiting density by its translates. Almost surely no such edge occurs. Simultaneous infinite clusters would require a crossing by connectedness, proving the desired exclusion.
