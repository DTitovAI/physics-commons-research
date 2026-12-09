# Five-dimensional packings on vertical lines above a dilated dual \(D_4\)

Denis Titov, independent researcher. Partial result for OpenPhysics-Bench Problem 53.

Normalize the minimum center distance to \(\sqrt2\). Write \(D_4=\{z\in\mathbb Z^4:\sum z_i\ \text{is even}\}\), \(h=(1,1,1,1)/2\), and \(D_4^*=\mathbb Z^4\cup(h+\mathbb Z^4)\). Fix \(a\ge1\). The horizontal projection of every center must belong to \(aD_4^*\). The centers may occur at arbitrary heights and each vertical line may be partially occupied or empty.

**Theorem.** The largest upper number density of such a packing in \(\mathbb R^5\) is

\[
 \nu(a)=\frac{1}{2a^4\,t(a)},\qquad
 t(a)=\max\!\left\{\sqrt{\max(0,2-a^2)},\,\frac{\sqrt2}{4}\right\}.
\]

A periodic packing attains this bound at every scale. Over the entire range \(a\ge1\), its greatest value is \(1/2\), attained at scale \(a=1\). Multiplying by the volume of a ball of radius \(1/\sqrt2\) gives packing fraction \(\pi^2/(15\sqrt2)\) at that scale. This equals the five-dimensional checkerboard lattice record.

### Upper bound, including nonperiodic packings

Use the representatives \(r_0=0,\ r_1=e_1,\ r_2=h,\ r_3=h-e_2\). They are in the two integer parity classes and the two half-integer parity classes modulo \(D_4\). Every distance between two different representatives is exactly one. Thus for each \(z\in D_4\) the four lines above \(a(z+r_i)\) form one group, and every allowed line occurs in exactly one group.

Put \(b=\sqrt{\max(0,2-a^2)}\). Distinct centers on different lines of one group have vertical separation at least \(b\) by Pythagoras. Distinct centers on the same line have vertical separation at least \(\sqrt2\). In any vertical interval of length \(H\), the group therefore contains at most \(1+H/b\) centers when \(b>0\). Counting the four individual lines gives a second bound \(4+4H/\sqrt2\), valid also when \(b=0\). Their minimum is at most \(4+H/t(a)\).

In a horizontal cube of side \(L\), the number of groups meeting the cube is at most \(L^4/(2a^4)+O_a((L+1)^3)\), uniformly in its position. Indeed the base lattice has covolume \(2a^4\), and expanding the cube by a bounded amount covers the bounded representatives and a fundamental parallelepiped for each counted lattice point. Take \(H=L\) and divide by \(L^5\). This proves the stated upper density for translated cubes. The same bound holds for growing balls by covering each ball by cubes on a fixed mesh of side \(L\), first sending the radius to infinity at fixed \(L\), then sending \(L\) to infinity. A fixed ball radius for the packed spheres makes the boundary correction vanish in converting number density to packing fraction.

### Attainment and optimization over scales

At height \(jt(a)\), \(j\in\mathbb Z\), place \(a(D_4+r_{j\bmod4})\). Within a layer the minimum distance is \(a\sqrt2\). Between different cosets the horizontal separation is at least \(a\), since a nonzero vector of \(D_4^*\) has length at least one, and the axial separation is at least \(t(a)\). Hence the squared total distance is at least two. Layers with the same coset are separated by at least \(4t(a)\ge\sqrt2\). The period cell has four centers and volume \(2a^4\cdot4t(a)\), giving exactly the upper bound.

Let \(u=a^2\). For \(1\le u\le15/8\) the quantity \(a^4t(a)\) is \(u^2\sqrt{2-u}\). Its square has derivative \(u^3(8-5u)\), so the minimum occurs at an endpoint. The squared endpoint values are \(1\) and \(50625/32768>1\). For \(u\ge15/8\), \(a^4t(a)=u^2\sqrt2/4\) is strictly increasing. Thus only the scale \(a=1\) attains the global maximum. Several packings can realize that scale.

### Scope and reproduction

Problem 53 asks for an unrestricted periodic construction denser than \(D_5\). The theorem excludes that possibility on the stated support for every \(a\ge1\). Packings with other projections and the regime \(a<1\) remain outside the theorem. The four-color layers at the record scale are classical. The contribution here is the matching upper bound for arbitrary occupations of the lines and the exact density profile under transverse dilation.

Run **python3 verify.py** to reconstruct the witnesses and verify the displayed arithmetic using fractions. The three separate inputs at \(a^2=1,3/2,15/8\) can also be inspected with the original benchmark command **python3 check.py DIRECTORY**. A verdict on an input certifies its periodic geometry. The upper bound for the entire class follows from the counting proof above.

Conway and Sloane introduced the laminated constructions in low dimensions. Cohn and Rajagopal give the history of the \(D_4\) layers and further five-dimensional packings of equal density. Salmon studies upper bounds under prescribed translational symmetry. Neither whole layers nor any prescribed period are hypotheses of the upper bound here. [Cohn and Rajagopal](https://arxiv.org/html/2412.00937v3#S4.SS1), [Salmon](https://arxiv.org/abs/2607.25254), [OpenPhysics-Bench, OpenRSI Foundation (2026)](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-d5-packing).
