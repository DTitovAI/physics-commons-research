# II. Two transverse widths and the overlap at short times

Assume the scaling of Theorem 1. Use $x,y$ for the two limiting side lengths when they occur as numbers. The spatial coordinate names in the path construction are as in [I](1-transfer.md). Time is the fourth direction. Pass to a subsequence as follows.

## An intermediate scale

For every rational $0<q<1$ extract simultaneous limits of $W(m,\lfloor b^q\rfloor)$. They are nonincreasing in $q$. Indeed convexity in the second side and $W(m,N-1)\le1$ give for $0\le i<j<N-1$
$$
 W(m,j)\le W(m,i)+\frac{j-i}{N-1-i}. \tag{5}
$$
Choose a continuity point $\theta\in(3/4,9/10)$ of the monotone extension. Set $s=2^{\lfloor\theta\log_2 b\rfloor}$, $h=2^{\lfloor(3/5)\log_2 b\rfloor}$. By squeezing between two rational powers using (5), for every $0<c<C<\infty$
$$
 \sup_{cs\le j\le Cs}|W(m,j)-d|\longrightarrow0,\qquad
 d\ge e^{-C_1 x}>0, \tag{6}
$$
where the supremum is over integers, and the last inequality follows from (4) with a universal $C_1$. No assertion about a unique plateau on all sublinear scales is needed.

## Open paths

In the construction of I take $0\le u<s$, $0\le v<h$. Stages $k\ge h$ now have no $z$ move. Let $P_{uv}$ denote these matrix products, $p=p_m$ the original line and $f$ the uniform average of $P_{uv}$. For $k\ge h$ the maximal edge usage is at most $1/(kh)$, so the sum of usage squares per stage is at most $4/h$. The middle costs at most $m/(sh)$. Consequently the total usage energy is bounded and for any fixed dyadic $K$ the limsup of the sum **outside** both sets of stages $k<K$ is at most $C/K$, since
$$
 (\log b)/h + m/(sh) \longrightarrow 0. \tag{7}
$$

For each fixed dyadic $K$, let $f_{ij}$ average over labels with $u=i,\ v=j$ modulo $K$. Then
$$
 \max_{i,j<K}\|f_{ij}-f\|_2\to0,\qquad
 \|f\|_2^2\to d,\qquad \langle p,f\rangle\to d. \tag{8}
$$
Here and below inner products use the marginal slice law and normalized matrix trace. It suffices to prove this for arbitrarily large fixed $K$.

First replace each path by $Q_{uv}$, which moves first in $z$ by $v$, then in $y$ by $u$, then along the full length $m$ and back in reverse transverse order. Sort the two end sections as in I without moving the long lane back. By (4) the cost per stage is $O(\sqrt{k/b})$ in root mean square, hence the replacement costs $O(\sqrt{s/b})=o(1)$ uniformly.

Next average over $u$ in its residue class for a fixed $v$. Choose $z$ as the transfer direction. In the $z=0$ slice the average over $Q_{u0}$ can be replaced at cost $O(\sqrt{s/b})$ by the average over $P_{u0}$ with just the $y$ moves. For the latter the usage sum of squares is $O_K(\log b+m/s)$: at stage $k$ a forward edge determines the residue modulo $k$, and a transverse one determines it by the layer, giving probability at most $\min(1,K/k)$. There are at most $3k$ steps on that stage. For the middle the usage is at most $K/s$. By (3) the squared change of this average on transporting the endpoints to slice $v$ is at most
$$
 C_K\frac h b(\log b+m/s)=o(1).
$$
The two $z$ connectors in $Q_{uv}$ implement exactly this comparison because the seam is outside the segment and the squared difference is gauge invariant. Sorting back gives, uniformly in $v$, agreement in probability $L^2$ with the average over $Q_{u0}$ in the chosen residue class. This step is why one width grows more slowly than the other.

Finally the inner product for $Q_{u0}$ and $Q_{u'0}$ is exactly $W(m,|u-u'|)$ by cancellation, with value 1 at zero separation. Against $p$ the answer is $W(m,u)$. In any fixed residue classes the fraction with separation or offset below $\delta s$ is at most $2\delta+O(K/s)$. Use (6) on the rest and then send $\delta$ to zero. All pairwise inner products of the residue averages, including their squared norms, tend to $d$, as do the overlaps with $p$. This proves (8).

In particular the average with an indicator of any event depending only on fixed low bits of the labels equals its probability times $f$ up to $o(1)$ in $L^2$. This includes signed edge occurrences in any fixed neighborhood of either endpoint.

[III. Endpoint energy](3-endpoints.md)
