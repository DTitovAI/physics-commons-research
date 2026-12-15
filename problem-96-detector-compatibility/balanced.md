# Balanced transmission. A detector must see four inputs or all eight

Supplement to [the unrestricted-retained-block theorem for covered records](proof.md). "Balanced" here means $X^*X=I_8/2$. The statement concerns exact zeros, with no tolerance on small entries.

**Theorem.** In a successful four-photon detection, every clicked detector row has either four or eight nonzero entries among the eight occupied inputs. If none has eight, the record is covered. Hence in **any** balanced network the total probability from all successes that use no fully populated row is at most $1/128$. In particular this proves the bound whenever every detector misses at least one input, without assuming any common sparsity pattern. The argument also gives a necessary form of the four nonzero entries relative to the GHZ legs.

The case involving all eight inputs is genuine. Section 4 exhibits a fully populated success. Thus this is a partial result even for the balanced benchmark target.

## 1. Basis and pairing

By pulling back a successful herald as in Section 2 of [the main proof](proof.md), write
$$
 P=a\prod_{i=1}^4 U_i+b\prod_{i=1}^4 V_i,\qquad ab\ne0 ,
$$
with the eight linear forms orthonormal, since the pullback is a scaled unitary. The polynomial is multiaffine. Its second derivative in any single input variable vanishes, so that variable occurs in at most one $U_i$ and at most one $V_j$, by the distinct quadratic monomials in the leg coordinates.

In the unitary matrix of the forms, a column supported on two rows forces those two rows to overlap on a second column by orthogonality. The two columns then form an isolated two-by-two unitary block, one row from each product, with no zero entry. A singleton column is isolated too. Pair the input variables in the two-by-two blocks as they stand and pair singleton columns from opposite products arbitrarily. Relabel to get pairs on which $U_i,V_i$ form a unitary basis. We call the first kind mixed and the second kind pure.

Fix a clicked row $d$, and write $D=\sum d_j\partial_{x_j}$. Commutation of derivatives gives $P=DQ$ for some multiaffine quintic $Q$. This is a necessary test on one row at a time. When pairing pure columns, match as many active ones from opposite products as possible, then pair remaining active ones with unused ones. Thus among pure pairs with one active variable all the active variables favor the same branch. This choice does not alter the mixed pairs.

## 2. Linear functionals that vanish on the image

Rescale each active variable by substituting $x_j=d_j z_j$ and keep unused variables unchanged. In these coordinates $D$ lowers by a sum of unit partial derivatives on the active variables. On a fully active pair $x,y$ (now denoting rescaled variables), use the sum $x+y$ and the difference $x-y$ as the degree-one basis. We call those factors plus and minus.

For a pair with a single active entry retain only the coefficient of that variable in its local degree one. On an untouched pair take any linear functional in degree one. On the full pairs examine the coefficient of a prescribed tensor of plus and minus factors. The following local functionals, extended by zero to all other degrees of their respective blocks, kill every derivative image on that block.

* A minus factor is read by taking the difference of the two coefficients. Indeed the derivative of $xy$ is $x+y$.
* Two plus factors on $(x,y),(u,v)$ are read by giving weight 1 to the four cross monomials and $-2$ to $xy,uv$. Each derivative of a squarefree cubic by the local sum of partials gives weights $1+1-2=0$. On degree one per pair this reads only plus times plus.
* One plus factor paired with a singleton active variable $z$ is read by giving weight 1 to $xz,yz$ and $-2$ to $xy$, ignoring the unused variable in the singleton pair. The local derivative of $xyz$ also sums to zero under these weights. Terms containing the unused variable remain invisible.
* A singleton alone is read by its active coefficient, since differentiating its pair cannot leave just that active variable. An untouched pair has zero local derivative.

Tensor the functionals on disjoint blocks. Their product kills $DQ$ since each summand differentiates in a single block. On the target, which has degree one in every pair, the indicated component is read up to a nonzero factor. Consequently all components with an **even** number of plus factors vanish under these singleton and untouched-pair projections. With at least one singleton, **all** components vanish, since an odd plus can be linked to that singleton.

## 3. Consequences for four pairs

Suppose there is a singleton. Project all singleton pairs to their active coefficient. At least one branch survives this projection individually: every mixed coefficient is nonzero, and the pure singletons were paired to favor the same branch. If any nonsingleton pair remains, the two residual products are independent when both survive. The projection is therefore nonzero, contradicting Section 2.

If all four pairs are singletons, the product of all four active variables must have zero coefficient. Since at least one branch survives individually, cancellation requires both and hence every pair is mixed. Swap the active choice for the inactive one in one pair. The coefficient cannot vanish again, by the invertibility of that pair's two-by-two basis matrix. But fix just that one inactive variable and no others among inactive variables in $Q$ and $P$. The degree-four polynomial in the active variables on the $Q$ side is a multiple of their product. Its derivative has four equal degree-three coefficients. On the $P$ side only the triple omitting the partner of the fixed inactive variable can occur. This is a contradiction. No singleton is possible.

If all pairs are active the row is fully populated. Otherwise there is an untouched pair, on which one can isolate either branch. Each branch separately can then contain only odd numbers of plus factors on the full pairs. In a product this forces every active leg to be purely plus or purely minus: two nonzero choices in one pair would supply both parities. Independence forces opposite signs for the two branches on each full pair. In the original coordinates this means proportionality to $(1/d_1,\pm 1/d_2)$ on that pair. Orthogonality forces $|d_1|=|d_2|$. Such a pair is mixed. Since both branches have odd plus counts the number of full pairs is positive and even, hence two. This proves the row alternative.

Although the pure pairing was allowed to depend on the tested row, all four-entry rows use only the fixed mixed pairs. If they are the only clicked rows, the record is covered. Apply the main theorem to the whole collection, including when other detector rows in the apparatus see all eight inputs.

## 4. Fully populated successes cannot be discarded

Use $X=I_8/\sqrt2$. Let $A$ be the sum of the four first-rail coordinate functionals and $B$ the sum of the four second-rail ones. Include four measured rows
$$
 (A+\mathrm i^k B)/(4\sqrt2),\qquad k=0,1,2,3.
$$
Their Gram is half the orthogonal projector onto the two uniform directions. Complete the detector matrix by any orthonormal bases of the two three-dimensional orthogonal complements within the respective rail sets, scaled by $1/\sqrt2$. Then $Y^*Y=I_8/2$.

Detect one photon in each of the four displayed rows. Their derivative product is $(A(\partial)^4-B(\partial)^4)/(4\sqrt2)^4$. Only two complementary monomials survive, with opposite amplitudes of magnitude $4!/(4(4\sqrt2)^4)=3/512$ after $X$. This is an exact GHZ success with probability $9/131072$ for this single record. Every clicked row touches all eight occupied inputs. This is neither a record improvement nor a count of the entire network.

See [the independent calculation](check.py) and [results](checks.txt). Sections 5 and 6 bound the fully populated successes jointly with four-entry successes. See [scope and prior work](sources.md) for the established unrestricted results.

## 5. A dense and a four-entry row cannot click together in a success

We sharpen the result using the unique preimage under a dense derivative. Suppose a success contains both sorts of rows. Use the mixed pairing from Section 1, completing pure pairs arbitrarily. The four-entry row uses two full mixed pairs $i,j$ and no others. Call the other two $k,l$. Now normalize instead by the dense row, so its derivative $D$ has all coefficients one. The four-entry row still has the same support. All rescaled forms in each pair remain linearly independent, though they need no longer be orthogonal.

Write $B_i=x_i+y_i,\ M_i=x_i-y_i,\ Z_i=x_i y_i$ in these new pair variables. By Section 2 the polynomial has only odd plus counts,
$$
 P=\sum_h a_h B_h\prod_{p\ne h} M_p+\sum_h b_h M_h\prod_{p\ne h} B_p.       \tag{3}
$$
Let $L$ be multiplication by the sum of all eight variables, discarding every monomial containing a square. Give squarefree monomials unit orthogonal norms. Then $L^*=D$, and $DL-LD=(8-2t)I$ in degree $t$, by acting separately on each variable. Thus on degree five $\|DQ\|^2=\|LQ\|^2+2\|Q\|^2$. The preimage $Q$ of $P$ in degree five is unique.

Use the linear involution $\mathcal C$ replacing each squarefree monomial by its complementary monomial in all eight variables. For the following equation $p,q,r$ range over indices other than $h$, with each unordered pair counted once:
$$
 -\mathcal C Q =
 \sum_h a_h \prod_{p\ne h} M_p+
 \frac13\sum_h b_h M_h\left(
       \sum_{\substack{p<q\\p,q\ne h}} B_p B_q-2\sum_{r\ne h} Z_r\right).    \tag{4}
$$
Indeed complementing again replaces $M_h$ by $-M_h$, $B_h$ by itself, and interchanges $Z_h$ and the local constant. The first term lifts by replacing $B_h$ with $Z_h$. The second lifts by multiplying $M_h/3$ by
$\sum_{r\ne h} Z_r B_p B_q-2\sum_{p<q,\ p,q\ne h} Z_p Z_q$, where $p,q$ in the first sum are the two remaining indices. Applying $D$ gives (3), using $DZ=B,\ DB=2,\ DM=0$. Uniqueness proves (4).

On the other hand $\mathcal C Q$ is proportional to the product of the other three detector forms with squares discarded. This follows by complementing the derivatives of the eight-variable input monomial, after rescaling the detector coefficients by the same dense row. In particular the cubic must be a multiple, in this square-zero algebra, of $e_i+e_j$, where $e_i,e_j$ are the two nonzero linear pieces of the four-entry row. Setting both pairs $i,j$ to zero in (4) forces $b_k=b_l=0$ from the independent terms $M_k Z_l, M_l Z_k$.

Consider now the simultaneous exchanges $x_p\leftrightarrow y_p$ in every pair. The involution sends $P$ to $-P$ by (3). By uniqueness of the two products in Section 2 of the main proof, it either preserves both branches projectively or interchanges them. It acts inside each pair.

* If it interchanges them, each leg in the first product has both plus and minus coefficients nonzero, since an eigenvector would remain on the same line. The polynomial is a nonzero scalar times that product minus its exchanged product. Every odd-parity coefficient is nonzero. This contradicts $b_k=b_l=0$.
* If it preserves them, each leg is an eigenvector and the two at any pair have opposite signs. Thus just one $a_h$ and one $b_h$ are nonzero, at the same index. This index must be $i$ or $j$, say $i$. Compare in (4) the two components having one variable in each of $k,l$, together with one in $j$ or one in $i$. They are respectively
$$
 a_i M_j M_k M_l,\qquad (b_i/3) M_i B_k B_l.
$$
In a product $(e_i+e_j)T$ both would use the very same component of $T$ on $k,l$. The nonzero tensors $M_k M_l$ and $B_k B_l$ are not proportional. This is impossible.

The two possibilities are exhausted. Repeated clicks cause no exception, since the lifting argument works one slot at a time.

## 6. A joint bound including fully populated rows

Let $\mathcal D$ be the rows with eight nonzero entries. Define the exact fraction
$$
 q=\frac{\sum_{r\in\mathcal D}\|Y_r\|^2}{\operatorname{tr}(Y^*Y)}
   =\tfrac14\sum_{r\in\mathcal D}\|Y_r\|^2 .
$$
It weights the row entries, not the fraction of rows or the event probability.

**Joint bound.** For every balanced eight-photon network,
$$
 P_{\rm success}\le \frac{(1-q)^4+24q^4}{128}.                            \tag{5}
$$
In particular $P_{\rm success}\le1/128$ for $0\le q\le 11/25$ (44 percent). The numerator is convex, equals one at zero and is $15592/15625$ at $11/25$. This rational threshold is a sufficient condition. It is not a proposed transition value or an optimum. The constant $1/128$ is attained in this class by the ring at $q=0$. In particular a balanced circuit attaining $1/128$ must have $q=0$ or $q>11/25$. Strict convexity gives a strict deficit for $0<q\le11/25$.

**Proof.** By Sections 3 and 5 the successes separate into two families. For the four-entry family keep only its used rows in Section 6 of the main proof. Their Gram has trace at most $4(1-q)$. Each of the four two-by-two block determinants has square root at most half the block trace. The product is at most $((1-q)/2)^4$. Multiplying by $2|\det X|=2/16$ gives the first term in (5).

For the fully populated family use the normalized detector vectors $d_r=\sqrt2\,Y_r^{\mathsf T}$. For a fixed list of four slots form the polynomial $\prod_{s=1}^4(d_{r_s}^{\mathsf T}x)$ and let $W$ be its squarefree part. The success probability of this record is
$$
 2^{-8}\|W\|^2/\prod_r m_r! .
$$
Indeed the multiaffine survivor polynomial is the complement of $W$, with the same norm on squarefree monomials. The normalized retained transformation $\sqrt2 X$ acts unitarily on the photon space, and the eight column factors give $2^{-8}$ in probability.

For a success, $W$ itself is a sum of two orthonormal product states with equal coefficient moduli. Each product uses four orthonormal one-particle forms, one per input pair. Together these two sets of forms are orthogonal complements. To see this, apply the pairing in Section 1 to the normalized survivor and then complement its monomials. This merely swaps the two coordinates of every pair, preserving orthogonality. Both product states separately are squarefree. Thus their inner products with $W$ equal their inner products with the full product before discarding squares.

For four columns $v_s\in\mathbb C^4$ one has
$$
 |\operatorname{per}(v_1,v_2,v_3,v_4)|\le\tfrac32\prod_s\|v_s\|.
$$
Expand by the first two columns and use Cauchy–Schwarz on the six complementary row pairs. For two unit columns $a,b$ the sum of the six squared two-row permanents is
$1+|a^*b|^2-2\sum_t|a_t b_t|^2\le1+\frac12|a^*b|^2\le3/2$.
This proves the inequality by homogeneity.

Let $E,F$ be the orthogonal projections onto the respective one-particle spans of the two branches of $W$. The overlap with either branch is the permanent in its orthonormal basis. Hence each of
$\frac32\prod_s\|E d_{r_s}\|$ and $\frac32\prod_s\|F d_{r_s}\|$ bounds $\|W\|/\sqrt2$ from above. Multiplying, using $\|Ev\|\|Fv\|\le\|v\|^2/2$, gives
$$
 \|W\|^2\le \tfrac9{32}\prod_s\|d_{r_s}\|^2.
$$
Summing the majorant over all dense multisets, with the exact factorials, gives at most
$$
 2^{-8}\frac9{32}\frac{(8q)^4}{4!}=\frac{24q^4}{128}.
$$
This proves (5). It also explains why a proof treating all dense multisets as qualifying will lose much of the available information. In the dense example of Section 4 the four fully populated rows have $q=1/4$, so (5) applies even though the earlier support criterion alone does not.

**Further checks.** [pair_test.py](pair_test.py) builds squarefree derivative matrices over the rationals without the parity formula. For an all-mixed target and rows in $\{0,\pm1\}^8$ it first filters by the individual derivative images. It solves each dense lift and tests the second derivative image for every surviving four-entry row. All $128\cdot48=6144$ such pairs fail ([output](mixed.txt)). This is a sample check of the proof, which applies over $\mathbb C$. The budget calculation at $q=441/1000$ exceeds the target, showing that this particular estimate no longer suffices there. This is not a physical counterexample.
