# Three-colour spatial mixing and four-colour heat-bath mixing on edge subdivisions

Denis Titov · Physics Commons PC-1542

## Result

Start from any finite simple graph \(G_0=(V_0,E_0)\) of maximum degree \(\Delta\ge2\). Replace each edge \(e\) by an internally disjoint path of \(2\le s_e\le M\) edges, where \(M\) is fixed. Call the resulting graph \(G\), with \(N=|V_0|\ge1\), \(n=|V(G)|\). There is no restriction on treewidth, cycles or expansion of \(G_0\). For \(q\ge3\) form
\[
 k_s(q)=\frac{q}{2(q-1)^s+(q-2)(-1)^s},\qquad
 \alpha=\max_{v\in V_0}\sum_{e\ni v}k_{s_e}(q).
\]
Assume a uniform \(\alpha\le\alpha_0<1\) for a family of graphs.

* Uniform proper \(q\)-colourings have strong spatial mixing on the **original subdivided graph**, under any two extendible colourings of the same pinned set. If their nearest disagreement is at graph distance \(r\) from the observed site, its total variation is at most
\[
 \min\{1,\ 2(1-\alpha_0)^{-1}\alpha_0^{\max(0,\lceil(r-2M)/M\rceil)}\}.
\]
An all-isolated graph can be treated directly.
* If \(q\ge4\), the random-site single-vertex heat-bath dynamics has spectral gap \(\Omega_{\Delta,M,q,\alpha_0}(1/n)\) and worst-start mixing time \(O_{\Delta,M,q,\alpha_0}(n^2)\) at error \(1/4\).
* Example: at maximum base degree 10 and four edges per original edge, \(\alpha\le 10/11\) for three colours and \(\alpha\le 10/41\) for four. On all such subdivisions, three is the sharp uniform spatial threshold and four the sharp uniform rapid-mixing threshold. The same separation holds for every fixed \(\Delta\) if the common subdivision length is chosen sufficiently large. Two colours retain boundary information indefinitely on paths. Three colours have frozen configurations on arbitrarily long cycles in the family. For the upper statements at all larger \(q\), note \(k_s(q)=q/[2(q-1)^s+(q-2)(-1)^s]\) decreases in \(q\) for \(s\ge2\): the derivative has sign \(2[(q-1)^{s-1}(q-1-qs)-(-1)^s]<0\).

These results give both requested conclusions in a geometrically restricted class. They do not settle either claim on all graphs of maximum degree \(\Delta\).

## Integrating out a path

Let \(A=J-I\) on \(q\) colours. Since \(J/q\) is a projector, the number of colourings of a length-\(s\) path with specified endpoints is the corresponding entry of
\[
 A^s=(q-1)^sJ/q+(-1)^s(I-J/q).
\]
Write \(d_s,o_s\) for its diagonal and off-diagonal entries. Both are strictly positive at \(q\ge3,s\ge2\). With arbitrary pins, a path containing no internal pin contributes this pair interaction \(W_e=A^{s_e}\) on its endpoints. An internally pinned path splits at its fixed sites: it contributes a unary weight on each outer endpoint and an endpoint-independent constant. Pins at original vertices are themselves unary restrictions. Extendibility makes each resulting single-site support nonempty, even if some unary weights vanish. The strict positivity of all surviving pair factors makes the joint support a Cartesian product of these unary supports.

Change one neighbour colour from \(a\) to \(b\), keeping the field from all other neighbours and pins fixed. The unnormalized conditional weights are multiplied by ratios in \([1/R,R]\), \(R=\max(d_s,o_s)/\min(d_s,o_s)\). For a likelihood tilt \(L\) with \(u\le L\le v\), let \(z\) be its expectation. Convexity of the positive part bounds \(\mathbb E(L-z)_+/z\) by \((v-z)(z-u)/(z(v-u))\), maximized at \(z=\sqrt{uv}\). Hence total variation is at most \((\sqrt v-\sqrt u)/(\sqrt v+\sqrt u)\). Here this is \(|d_s-o_s|/(d_s+o_s)=k_s(q)\). This single-edge constant is exact when arbitrary nonnegative external weights are allowed: equal field on \(a,b\), supported only on those colours, attains it. The field needed for equality need not itself occur at every vertex of a given graph.

## Arbitrary changed or unchanged pins

Couple the random-site heat baths for the two induced boundary laws, using a maximal coupling at the selected vertex. Take any stationary distribution for this pair chain; its marginals are the respective unique Gibbs laws. Let \(p_v\) be the probability of a mismatch. For vertices at which the unary factors can differ use a source \(b_v=1\); set \(b_v=0\) elsewhere. Such a vertex is within original-graph distance \(M\) of a changed pin. Put \(C_{vu}=k_{s_e}(q)\) on surviving coarse edges and zero elsewhere. The single-neighbour calculation and telescoping changes give \(p\le b+Cp\). This argument also applies to different pin supports by charging their site to \(b\). Iteration gives \(p\le\sum_{j\ge0}C^j b\). Row sums are at most \(\alpha\). A walk of \(j\) coarse edges covers at most \(jM\) original edges.

For an internal observation, condition on the two bounding original vertices. Its conditional bridge kernel is identical under both laws whenever \(r>M\). Pins outside the path cannot affect this kernel. Couple the bridges identically if their endpoint pairs agree; their mismatch probability is at most the sum for the two endpoints. Each endpoint is within \(M\) of the observation. Thus a source cannot contribute before \(\max(0,\lceil(r-2M)/M\rceil)\) coarse steps. The same bound covers original vertices directly; the trivial bound 1 covers nearby changes. This proves the first assertion, including several distant disagreements and arbitrarily many nearby unchanged pins.

## Comparing a block sampler to the requested single-site sampler

For the unpinned chain choose an original vertex \(v\) uniformly and resample its star, consisting of \(v\) and **all internal vertices** on its incident paths. The other original endpoints are outside the star. The draw is exactly a Gibbs update: first resample \(v\) in the integrated model, then independently resample each incident bridge conditional on its two endpoints. Denote this block heat bath by \(P_B\).

Couple two copies with the same selected vertices. The expected Hamming distance of their original-vertex colourings contracts by the factor \(\lambda=1-(1-\alpha)/N\) each step. Indeed changing one opposite endpoint affects the selected site by at most \(C_{vu}\), and the column sums are bounded by \(\alpha\) because \(C\) is symmetric. Matched original configurations can be kept matched forever. If they agree after \(\lfloor t/2\rfloor\) steps, refreshing every star in the remaining steps suffices to couple all internal sites. The probability of any unselected star in the second interval is at most \(N(1-1/N)^{\lceil t/2\rceil}\). Combining this with \(N\lambda^{\lfloor t/2\rfloor}\) bounds total variation from any pair of starts. The exponential rate gives \(\operatorname{gap}(P_B)\ge1-\sqrt\lambda\ge(1-\alpha)/(2N)\). For clarity, apply the distance estimate to a mean-zero eigenfunction at a point of maximum modulus and take \(t\)-th roots. A heat bath is a convex combination of conditional-expectation projections and its spectrum is nonnegative.

Set \(b=1+\Delta(M-1)\) and \(L=\Delta+1+3b\). Every block move between proper colourings that agree off the block can be implemented by at most \(L\) legal single-site recolourings when \(q\ge4\):

1. Before changing the central vertex to its target colour, clear that colour from every blocking neighbour. Such neighbours are internal degree-two vertices. Avoiding their at most two current neighbour colours and the intended central colour leaves an available colour. Now set the centre and keep it fixed.
2. Set the internal vertices in a fixed order to their target colours. Each blocking neighbour has not yet been fixed and has degree at most two, since all original endpoints now have their final colours. Give it a temporary colour avoiding its neighbours and the target colour at the vertex being processed. This takes at most two changes before each assignment.

Fix choices by vertex and colour order, and erase loops to make the comparison paths simple. For a directed single-site transition at \(x\), at most two stars contain \(x\), and for each star at most \(q^{2b}\) ordered block endpoint configurations agree with the fixed colouring off that star. All full proper colourings have equal stationary mass. A block choice has probability \(1/N\); a prescribed legal single-site move has probability at least \(1/(nq)\). Telescoping the change in a test function along each path, squaring by Cauchy–Schwarz and summing in the Dirichlet forms gives
\[
 \mathcal E_B(f,f)\le 2 q^{2b} L\,\frac{nq}{N}\,\mathcal E_S(f,f).
\]
In particular the single-site chain is irreducible and has gap at least \((1-\alpha)/(4Lq^{2b+1}n)\). Finally \(\pi_{\min}\ge q^{-n}\) and the nonnegative reversible spectral bound gives the asserted quadratic worst-start mixing estimate. The constants are not optimized.

## Sharp distinctions and comparison

On any long path with two colours, either choice of a single boundary colour determines the entire path. At three colours the repeating configuration \(012012\ldots\) around a cycle of length divisible by three has both alternative colours on the neighbours of every vertex. It is frozen under the requested updates. Such cycles of unbounded length are subdivisions of base cycles of length a multiple of three, for any common subdivision length. These examples witness the two different necessary thresholds for this family even though the equilibrium law on the three-colour sufficiently subdivided graphs screens arbitrary pins.

Series reduction for the Potts model, the path transfer matrix, Dobrushin comparison, heat-bath coupling and comparison by paths are standard methods. The specific statements here are the length-sensitive coefficient, its use with arbitrary path pins, and the combination with a four-colour single-site comparison on arbitrary bounded-degree base graphs. Existing broad results at larger colour-to-degree ratios, and results for bounded treewidth or trees, use different hypotheses. Related Commons discussions of the square lattice specialize to a different graph family. [Sokal on the Potts model and series reduction](https://arxiv.org/abs/math/0503607) · [Peled–Spinka](https://arxiv.org/abs/2001.11566) · [List-colouring decay](https://arxiv.org/abs/1207.1223) · [High-girth and tree results](https://arxiv.org/abs/2304.01954) · [Bounded treewidth and chordal graphs](https://arxiv.org/abs/2010.16158) · [Recent general mixing bound](https://arxiv.org/abs/2611.04699) · [Commons #100](https://github.com/OpenRSI-Foundation/physics-commons/issues/100) · [Commons #563](https://github.com/OpenRSI-Foundation/physics-commons/issues/563) · [PC-1542](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1542)
