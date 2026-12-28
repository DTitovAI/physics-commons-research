# A numerical bound for the correction lemma, certified by integer operations

This gives an alternative to the compactness proof in §3 of [the main text](proof.md). One can use $K=2\cdot10^{36}$ directly throughout. This upper bound on a local control cost is intentionally crude. It is unrelated to a numerical estimate of the optimal echo constant.

## A regular positive identity

Use the positive word of [Zhang and Cui, §6](https://github.com/DelicateNorman/dipolar-echo-overhead/blob/37968a0b8d591e712e735bb4a5c83ad0262bd55d/proof.md) in their unscaled units. It reverses $Z$ for time 220 through degree five. Append a physical $Z$ dwell of 220 and convert to absolute-$dx$ units, doubling all $Z$ dwells. The result has 829 positive segments and length 2400. The encoding at the start of [stress.py](stress.py) specifies the list, grouping equal neighboring letters. Direct tensor multiplication verifies all 62 nonconstant coefficients vanish.

Scale this word to total length one. Allow additive perturbations $h$ of the lengths numbered 1 through 13 and 18 (one-based) in these units. Write $f(h)$ for the fourteen local coordinates of §2. Then $f(0)=0$. Its differential $J$ at zero is invertible, with
$$
 \|J^{-1}\|_{\infty\to\infty}<3\cdot10^{15}.
$$
The computation is rational. To reproduce the columns, take the prefix $P$ before the varied dwell and its velocity letter $V$. In the truncated algebra the differential of the product is $PVP^{-1}$ since the full word is the identity. The inverse prefix reverses each tensor word and multiplies its coefficient by the sign of its degree. At degree $d$ divide the result on unscaled prefixes by $2400^{d-1}$. Apply the shuffle tests of §2 and invert by exact elimination. The code selects the indicated first independent columns during a left-to-right scan and prints their indices.

## Quantitative neighborhood

For $\|h\|_\infty\le r=10^{-20}$ all lengths stay positive and their sum stays below 2. Each mixed second derivative of a degree-$d$ tensor word coefficient has absolute value at most $2^{d-2}/(d-2)!$ for $2\le d\le5$. Indeed differentiate by inserting two letters at their prescribed places, or their ordered product in a single exponential for a repeated derivative. Bound every velocity component by one and sum all compositions of the remaining degree in the product of exponentials. The bound is at most 2. Each coordinate uses at most 24 terms counting multiplicity. Hence $Df$ is Lipschitz in the max operator norm with constant $H=2\cdot24\cdot14^2<10^4$ on this box.

For $\|z\|_\infty\le10^{-36}$ use the map $h\mapsto h+J^{-1}(z-f(h))$. Its Lipschitz constant is at most $\|J^{-1}\|Hr<1$, and its image has norm bounded by $\|J^{-1}\|(10^{-36}+Hr^2/2)<r$. Thus $f(h)=z$ has a solution. To cover the unit box, choose $D=10^{36}$, divide every degree-$j$ target by $D^j$, realize the resulting small vector, and dilate by $D$. The length is at most $2D$. When the first three coordinates $x,v,w$ vanish, $D=10^{12}$ suffices since the first allowed degree is three. When only degree five is required, $D=2\cdot10^7$ suffices. The latter factor alone would be insufficient for the entire box.

The main proof uses the first successful integer in §3, so none of these large explicit bounds needs to be used for that search. This calculation also independently verifies that both signs of small errors can be corrected with positive durations.
