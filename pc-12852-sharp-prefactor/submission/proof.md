# The sharp leading constant for the multiqubit separability radius and an exact real tensor norm

Denis Titov · Independent researcher · [Physics Commons PC-12852](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12852)

## 1. Results

Let $D=2^N$, $s_N=1/(D r_N^2)$ for the Hilbert–Schmidt inradius in the question, and put

$$
 f_N=\frac{3^N+2+(-1)^N}{4}.
$$

I obtain the unrestricted asymptotics
$$
 \boxed{ r_N=2\,6^{-N/2}\big(1+O(N^{-2})\big),\qquad
 A_N=4(2/3)^N\big(1+O(N^{-2})\big). }
$$
The relative error applies to the prefactor. Here $A_N=D/(1+s_N)$ is the purity parameter in the question. More precisely, using the four-site value from [#2833, §§2–5](https://github.com/DTitovAI/physics-commons-research/blob/424782876a3a33ad6859eb9ed963eec0f523dfe1/pc-12852-qubit-inradius/proof.md), for $N\ge4$,
$$
 f_N\le s_N\le b_N=f_N+
 \frac{3^N}{(N+1)(N+2)}
 \sum_{\substack{5\le j\le N\\ j\ {\rm odd}}}
 \frac{2j(j+1)}{3^j}. \tag{1}
$$
This replaces $s_N\le21\cdot3^{N-4}$ from [#2833](https://github.com/OpenRSI-Foundation/physics-commons/issues/2833). At five sites the upper endpoint drops from 63 to $437/7$, with lower endpoint 61. Section 5 gives a proof of the asymptotics independent of the four-site result.

For states all of whose proper marginals are maximally mixed, the sharp radius **at every** $N\ge3$ is $1/\sqrt{D f_N}$. The key is an exact norm theorem for arbitrary real multilinear forms on copies of $\mathbb R^3$. The attaining quaternion construction is due to [Hildebrand](https://arxiv.org/abs/quant-ph/0702040), who also treats the low-order tensor problem. The new arguments below are an orientation induction in arbitrary order and a count of omitted sites in the full witness optimization. The exact unrestricted finite-$N$ values at three and at five or more sites remain open in this work.

## 2. A dimension-three tensor theorem

For an order-$m$ real multilinear form $T$ let $|T|$ denote its coefficient Frobenius norm, and $\|T\|_\epsilon$ its maximum absolute value on products of unit vectors. The following sharp inequality holds for every $m\ge1$,
$$
                       |T|^2\le f_m\|T\|_\epsilon^2.                 \tag{2}
$$
Work on the closed ball $\|T\|_\epsilon\le1$. Slicing by any unit vector $x$ in one slot gives a tensor $T_x$ in the corresponding lower order ball. The function $|T_x|^2$ is a positive semidefinite quadratic form in $x$ of trace $|T|^2$. Fix an ordering of slots for the construction.

For even $m\ge2$ we construct alongside (2) a continuous odd real function $g_m(T)$ which is nonzero whenever $|T|^2>f_m-1$. The base $m=2$ uses the determinant. All three singular values are at most one, and singular matrices have squared norm at most two. Order one is immediate.

**Even to odd.** Given the assertion at even order $m$, let $L$ have order $m+1$. On every great circle the continuous odd function $x\mapsto g_m(L_x)$ has a zero. The top eigenvalue of the slice quadratic form is at most $f_m$. The second is at most $f_m-1$, by applying the zero test in a plane spanned by two top eigenvectors. Therefore
$$
                 |L|^2\le3 f_m-2=f_{m+1}.
$$
If $|L|^2> f_{m+1}-1=3(f_m-1)$, the top eigenvalue exceeds $f_m-1$ and is simple. Choose its unit eigenvector $v(L)$ with $g_m(L_{v(L)})>0$. This is well-defined and continuous by local continuous choice of a simple eigenvector and the nonvanishing sign test. In addition $v(-L)=-v(L)$.

**Odd to even.** Let $T$ have order $m+2$. Summing three slice bounds gives $|T|^2\le3 f_{m+1}=f_{m+2}$. When $|T|^2>f_{m+2}-1$, completing any unit $x$ to a frame gives $|T_x|^2>f_{m+1}-1$. Hence
$$
                      \phi_T:S^2\to S^2,\quad x\mapsto v(T_x)
$$
is continuous and odd. Its degree is odd, hence nonzero. Degree is locally constant in $T$ on this open superlevel since the maps vary uniformly on a compact sphere and close maps are homotopic. Replacing $T$ by $-T$ composes on the target with the antipodal map of degree $-1$. Set
$$
               g_{m+2}(T)=(|T|^2-f_{m+2}+1)\,
                              {\rm sign}(\deg\phi_T)
$$
there and zero elsewhere. The factor tending to zero gives continuity at the boundary. This completes the induction.

Here is the degree fact used above. A continuous odd map of $S^2$ descends to the real projective plane. The induced map on the fundamental group takes a generator to a generator, as a path between antipodes lifts after mapping to another path between antipodes. Thus it fixes the nonzero degree-one class in mod-two cohomology and also its square, the top class of the projective plane. The latter identity follows also by intersecting two generic projective lines in one point. The mod-two degree downstairs equals the parity of the degree upstairs. For a smooth odd map and a regular value this follows by counting preimages, since exactly one point of each preimage pair maps to the chosen lift. For a continuous map approximate uniformly by a smooth map into Euclidean space, antisymmetrize and normalize. A sufficiently close approximation is homotopic through odd maps by normalized interpolation.

**Sharpness.** Identify each input with an imaginary quaternion. Take the real component of the ordered product for even $m$ and a fixed imaginary component for odd $m$. Quaternion norm multiplicativity gives injective norm at most one. On the basis $\mathbf i,\mathbf j,\mathbf k$ the product is, up to sign, one of the four quaternion units. Right multiplication by the three imaginary units sends any unit to the other three modulo signs. Thus counts start at $(1,0,0,0)$ and evolve by the all-ones matrix minus the identity. The count in the chosen component is $f_m$, exactly its squared coefficient norm.
## 3. Equality geometry

In odd order $m\ge3$ equality forces the spectrum of every one-slot slice quadratic form to be $(f_{m-1},f_{m-1}-1,f_{m-1}-1)$ by saturation of the three eigenvalue bounds. In even order all eigenvalues equal $f_{m-1}$. This holds in any slots because the argument can be reordered.

For even order $m\ge4$, $|T|^2=f_m$ in the unit ball, and **any two** fixed slots, there exists an orthogonal $O$ such that for unit $x,y$,
$$
                     |T_{x,y}|^2=f_{m-2}-1+(y\cdot Ox)^2.            \tag{3}
$$
Indeed $T_x$ attains the odd bound. The excess over $f_{m-2}-1$ is therefore $(y\cdot v(T_x))^2$. Interchanging the slots gives a rank-one orthogonal projection quadratic in $x$ for each unit $y$. Set $y=v(T_{x'})$. The latter projection attains one at $x'$, so
$|v(T_{x'})\cdot v(T_x)|=|x'\cdot x|$. The images of the coordinate vectors are orthonormal. In that basis component $i$ of the image of $x$ has modulus $|x_i|$. Its sign is positive on $x_i>0$ by connectedness and the value at the $i$th coordinate vector, and negative on $x_i<0$ by oddness. This proves (3). No classification of the full collection of compatible pair maps is assumed.

## 4. State geometry and physical sharpness

Use Pauli coordinates $c_J=\operatorname{Tr}(\rho\sigma_J)$ with the identity allowed at each site. The all-identity coordinate is one, and the sum of squares of the others equals $D\operatorname{Tr}[(\rho-I/D)^2]$. A pure product has nonconstant vector $p(x)$ whose entries are the products of one Bloch component per nonidentity site for $x_i\in S^2$. Full separability is membership in $K=\operatorname{conv}\{p(x)\}$. This body contains the signed coordinate vectors by averaging signs with prescribed parity on the chosen sites and independent random signs elsewhere.

The polar description of the centered inradius thus uses forms
$$
       F(x)=1+\sum_{\varnothing\ne J\subseteq[N]} T_J(x_J)\ge0,
       \quad S=\sum_{J\ne\varnothing}|T_J|^2 .
$$
Here $J$ denotes a support and the tensor on it includes all three Pauli choices per site. The squared inradius of $K$ is $1/\max S$, by distance to supporting planes. A maximum exists by the signed coordinate bound. The top layer satisfies $\|T_{[N]}\|_\epsilon\le1$ by multiplying the values $F(\eta_1 x_1,\ldots,\eta_N x_N)$ by the sign product and averaging over independent uniform signs. Their unsigned mean is one. Thus
$$
                  |T_{[N]}|^2\le f_N.                                \tag{4}
$$

All proper marginals maximally mixed means precisely that only the top layer may be present in the nonconstant state coordinates. The section of $K$ is exactly the convex hull of the signed product tensors in this layer. Projection gives necessity. Averaging pure products over signs of fixed total parity gives sufficiency, since it cancels every proper nonconstant monomial. Its polar is the injective unit ball, so (2) gives squared radius $1/f_N$ in coordinates.

For both problems the physical restriction causes no loss. Let $T$ be the quaternion extremizer and $M$ its traceless Pauli sum, so $\operatorname{Tr}M^2=D f_N$. The form $1+T$ is admissible, and $(I-(1+\delta)M/f_N)/D$ violates its halfspace for every $\delta>0$. At $\delta=0$ this matrix is strictly positive. Indeed $\lambda_{\max}(M)\le\sqrt{(D-1)f_N}$ by tracelessness and Cauchy–Schwarz. For $N\ge4$ one has $f_N>D-1$. For $N=3$, equality in the eigenvalue bound would make $(I+M)/D$ pure, with all two-qubit marginals maximally mixed, impossible by the Schmidt rank across one versus two qubits. Small positive $\delta$ is therefore allowed. This proves sharpness in the section. In the full space $\max S\ge f_N$. If equality holds the same example works. Otherwise the nearest supporting distance is strictly inside the positivity ball, whose squared radius in coordinates is $1/(D-1)$ by the same eigenvalue bound. In all cases $s_N=\max S$ for $N\ge3$.

## 5. All layers and the leading constant

For the proof write $s_j$ for the maximum over normalized nonnegative forms also at $j=1,2$. We only need $s_1=1$ directly. The following variation is included to make clear why the omission terms can be retained. It uses the boost from [#2833, §4](https://github.com/DTitovAI/physics-commons-research/blob/424782876a3a33ad6859eb9ed963eec0f523dfe1/pc-12852-qubit-inradius/proof.md).

At a maximizer of length $S=s_N$ fix site $i$. Denote the form with this slot omitted by $F_0$ (the coefficient of the constant in that slot), and its linear part evaluated at unit $z$ by $F_z$. The respective constants are $1,c=a\cdot z$. Write primes for deletion of a form's constant and put $P_i=|F_0'|^2$, $q=|a|$. Apply the real hyperbolic rotation mixing the scalar and direction $z$ at this site, with diagonal $\cosh t$ and off-diagonal $\sinh t$. It preserves the forward Lorentz cone, hence positivity since multilinear extension from spheres to balls preserves nonnegativity. Normalize by $\cosh t+c\sinh t$. Stationarity of the squared norm including the constant gives
$$
      4\langle F_0,F_z\rangle=2(1+S)c,\qquad
      2\langle F_0',F_z'\rangle=(S-1)c .
$$
If $b\ge s_{N-1}$, then $|F_0'\pm F_z'|^2\le b(1\pm c)^2$ by conditioning. Nonnegative forms with zero constant vanish by averaging. Taking the half-difference gives $|F_z'|\le\sqrt b$. Using stationarity along $a$ and then adding the averaged sign bounds over a frame yields
$$
        P_i\ge\frac{(S-1)^2}{4b}q^2,\qquad
        S+2P_i\le3b+(b+1)q^2.                                         \tag{5}
$$
In the second inequality $\sum_z |F_z'|^2=S-P_i-q^2$ over the frame.

For $N\ge3$ we can retain **most** of the omission charge by (5) alone. To retain all of it we also use the better sign at each direction. Indeed expansion using the stationarity identity gives
$$
 P_i+|F_z'|^2\le b(1+c^2)-|S-1-2b|\,|c| .
$$
Choose an orthonormal frame where the three $|c|$ are $q/\sqrt3$. Thus
$$
 S+2P_i\le3b+(b+1)q^2-\sqrt3|S-1-2b|q .                              \tag{6}
$$
For (1) take $N\ge5$, $b=b_{N-1}$, $b_4=21$. The recurrence below gives $21\le b\le21\cdot3^{N-5}$ and $b\ge f_{N-1}$ by induction. Then $S\ge f_N\ge(81/28)b$, so $\sqrt3(S-1-2b)> b+1$. Since $q\le1$, (6) gives $S+2P_i\le3b$. Summation over all sites now counts every lower nonconstant layer at least once,
$$
 \sum_iP_i=\sum_{J\ne\varnothing}(N-|J|)|T_J|^2\ge S-f_N .
$$
Consequently
$$
                  S\le b_N=\frac{3N b_{N-1}+2 f_N}{N+2}.
$$
As $3f_{N-1}-f_N$ equals two at odd $N$ and zero at even $N$, the recurrence preserves the asserted bounds on $b_N$. Multiplying $(b_N-f_N)/3^N$ by $(N+1)(N+2)$ and taking successive differences gives (1). The sum converges. This proves the claimed asymptotics by $r_N=1/\sqrt{2^N s_N}$ and $A_N=2^N/(1+s_N)$.
**Independent starting bound for the asymptotics.** To dispense with the earlier four-site theorem, at $N=2,3$ take $b=1,3$ respectively. Since $S\ge f_N$, (5) implies $2P_i\ge (b+1)q^2$ and gives the successive bounds 3 and 9. For $4\le N\le8$ start with $c_3=9$, take $b=c_{N-1}$ and use
$$
                    c_N=\frac{3N c_{N-1}+ f_N}{N+1}.
$$
Indeed $b\le3^{N-2}$, $S\ge f_N\ge(9/4)3^{N-2}$ and $(9x/4-1)^2\ge4x(x+1)$ for $x\ge9$. Thus $P_i\ge(b+1)q^2$ and $S+P_i\le3b$. Sum as before. The successive bounds are $129/5,224/3,1527/7,641,5675/3$. From $N=9$ onward use the two-unit recurrence of (1) starting with $c_8$. Its one-step input $b$ lies between $f_{N-1}$ and $c_8\,3^{N-9}$. Hence $S/b\ge3^9/(4c_8)>13/5$ and $\sqrt3(S-1-2b)>b+1$ as $b\ge1641$. This justifies (6) with the entire omission charge. The same convergent sum argument applies with a finite extra starting term.

**Limitation.** Equation (4) is sharp for the highest layer. A maximizer could lose length on that layer while gaining more on proper subsets. The counting step charges each such subset by its number of omitted sites, which can be just one. At odd orders the two-unit gap between $3f_{N-1}$ and $f_N$ remains in the recurrence. Neither top-layer rigidity nor positivity of a single marginal alone rules out this compensation.
