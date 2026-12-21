# Uniform locality for arbitrary Dicke selections by weighted overlaps and a common buffer

Denis Titov · Independent researcher · PC-3778

## 1. Question and results

There are N labelled sites on a ring, each with alphabet $[d]$, $d\ge2$. For a word $u$ let $c(u)$ count its letters. The target at occupation $m$ is the normalized equal superposition $D_m$ of all words with counts $m$. The selection $K=K_N$ is arbitrary. We allow site-dependent interactions on intervals of length at most $r\le N$. A right factor on a set $A$ means a term $L_A(I-\Pi_A)$ on that same set, where $\Pi_A$ projects on the sum of the local supports of the selected states. Individual terms may be non-Hermitian. We count the support of the whole term. We give criteria both for consecutive intervals and for cardinality with no geometric restriction.

The energy image is recalled in §2 from [#484](https://github.com/OpenRSI-Foundation/physics-commons/issues/484). For the remainder $R$ after subtraction, or indeed any given sum of local operators, the new results are these.

* **Intervals.** For $r\le k\le L=\lfloor N/d\rfloor$, consistency of one graph of differences with edge thresholds at least $k$ is necessary and sufficient for range $k$. Its word lengths are $r-1$ and $r$, independent of $k$. There are at most $1+Nd^r$ vertices per charge after merging. One pass in decreasing threshold gives an obstruction number $h_N$. For fixed $d,r$ a sequence of annihilating remainders has a uniform interval bound exactly when $h_N$ stays bounded.
* **Arbitrary supports.** A second test on backgrounds with at most $r$ exceptional letters is necessary at size $k$ and sufficient at size $r+d(k-1)+1$. This gives a separate necessary and sufficient condition for bounded size.
* On three faces the exact minimal interval can be $q+2$ for any $q\ge1$, growing with $N$, while the exact minimal size is three. Even annihilating the entire intersection of the local kernels at range three does not guarantee a uniformly bounded interval decomposition.

These are criteria on the data at each $N$. For unrestricted sequences they characterize the uniform obstruction, without assuming that a finite initial segment predicts an arbitrary infinite sequence. There is also a finite linear test for the bounds to hold for **all** remainders at once (§7).

## 2. Energies and local coordinates

Pad the densities to range $r$. In a uniformly sampled labelled word $w$ of composition $m$, let $X$ count all cyclic occurrences of each $r$-word. Write $\mu_m=\mathbb E X$, $C_m=\mathrm{Cov}(X)$. Precisely the assignments
$$
 E_m=\mu_m^{\mathsf T} f,\qquad f\in\ker\left(\sum_{m\in K} C_m\right),\quad f\in\mathbb R^{d^r}
$$
occur. Use the sum of translates of the real diagonal density $f$. Indeed its value has zero variance on every selected class. Conversely, in the eigenvector equation at a row $w$ of composition $m$, multiply by the square root of the class size. The contribution of an interval is the sum of its matrix row over input words with the same local composition. Taking real parts and averaging over translations gives one $f$ whose cyclic sum is $E_m$ on every selected class. This proves the assertion as in #484. Subtracting this representative gives $R$. Two different choices need not give identical locality tests. The tests below apply to the specified remainder, and §7 also covers choosing the representative.

On any set $A$ the support of $\Pi_A$ is spanned by the $D_v$ of size $|A|$ with $v\le m$ for some $m\in K$, by grouping the superposition according to the outside word. Thus a matrix $T$ is a right factor exactly when every row sums to zero on each such input class. Indeed this is $T\Pi_A=0$. Padding a right factor preserves this property.

Split all matrices by **output minus input** occupation $b$ with $\sum b_j=0$. Each charge component of a right factor remains one because $\Pi_A$ respects occupation. It suffices to handle charges occurring in the given densities. For a term of charge $b$ define
$$
 F_T(u)=\sum_{v:\ c(v)=c(u)-b}T_{u,v}.
$$
An empty sum is zero. Upon padding by identities this function just ignores added letters. A function on output words can be lifted to an operator of this charge exactly when it vanishes for $c(u)\not\ge b$. Put its value into one chosen column of the prescribed composition in each other row. This elementary lift will be used repeatedly.

For $m$ form the upper bound $M=m+b$ and discard it if any coordinate is negative. The remaining vectors $M$ have sum $N$. The right-factor condition is precisely $F_T(u)=0$ whenever $c(u)\le M$ for some remaining box. The lower restriction $c(u)\ge b$ holds automatically at any nonzero row sum. Each discarded box is irrelevant since no such test word exists.

## 3. A difference equation before compression

Write the original range-$r$ row functions for one charge as $F_i$ with $i$ modulo $N$. Pad on the right to $k\ge r$. For $2k\le N$, an interval decomposition into right factors of length $k$ exists exactly when there are functions $g_i$ on $(k-1)$-words, zero for $c(v)\not\ge b$, such that
$$
 F_i(w_1\ldots w_r)=g_i(w_1\ldots w_{k-1})-g_{i+1}(w_2\ldots w_k)
 \qquad(c(w)\le M\text{ for some }M). \tag{1}
$$
For $k=1$ use the empty word. Lift $g_i$ as in §2 and subtract the telescoping differences from the given densities. Equation (1) makes every resulting density a right factor.

For necessity subtract a proposed decomposition, padded and grouped at its starting sites, to get a zero sum of $k$-interval densities. Every such list is a sum of neighboring transfers of operators supported on the $(k-1)$-overlaps. To see this, use a single-site basis of identity and traceless occupation-homogeneous matrices (off-diagonal matrix units and diagonal differences suffice). For each tensor string with nonempty support contained in some $k$-window the eligible starts form one consecutive interval of starts. Indeed unwrap at one supported site. All windows containing it have starts between $-k+1$ and zero, and every other supported site has a unique offset in $[-k+1,k-1]$ as $2k\le N$. Each further site gives another interval restriction. The coefficients of that string sum to zero, so their cumulative sums transfer across consecutive overlaps. The identity string transfers around the connected ring in the same way. Charges are preserved. Taking row sums of the transfers gives (1).

## 4. Short words and the weighted graph

Assume $r\le L=\lfloor N/d\rfloor$ and restrict $r\le k\le L$. For each retained $M$ introduce variables $x_{M,i,p}$ for $|p|=r-1$ and $c(p)\le M$. Use a common zero vertex. Insert the following equations as edges with integer thresholds. An edge is active at $k$ if its threshold is at least $k$.

1. **Internal edges**, threshold $L$. For every $r$-word $u$ with $c(u)\le M$ impose
$$
 x_{M,i,u_{1:r-1}}-x_{M,i+1,u_{2:r}}=F_i(u).
$$
2. **Overlap edges**, threshold $\min(L,1+\sum_j\min(m_j,m'_j))$. Equate $x_{M,i,p}=x_{M',i,p}$ whenever both variables exist.
3. **Zero edges**, threshold $\min(L,N-m_j)$. If $c_j(p)<b_j$ impose $x_{M,i,p}=0$ for this $j$.

**Theorem 1.** Consistency of these active edges for every charge is equivalent to an interval right-factor decomposition of range $k$.

*Proof.* On each box separately choose a letter $a$ with $M_a\ge L$. Suppose (1) holds. Two $(k-1)$-words $v,v'$ in this box sharing their first $r-1$ letters have the same $g_i$. To see it, move forward from $a^{k-1}$ at site $i-k+1$ to $v$ at site $i$ by appending its letters in order. The intervening $k$-words lie in the box because the number of non-$a$ letters of each kind never exceeds that in $v$ and $k\le M_a$. Their first $r$ letters depend on at most the first $r-1$ letters of $v$. Telescoping (1) proves the assertion, also for $v'$. Every short prefix in the box extends, for instance by appending $a$'s. Denote this common value by $x_{M,i,p}$.

Every eligible $r$-word extends in the box to a $k$-word, giving the internal edges. Two boxes have a common extension of $p$ to length $k-1$ exactly when $\sum_j\min(M_j,M'_j)\ge k-1$, as $p$ already fits both. The sum is unchanged by subtracting the common shift $b$. This proves the threshold for agreement. Finally if $c_j(p)<b_j$, an extension in the box still deficient in $j$ exists exactly when
$$
 k-1\le\sum_{\ell\ne j} M_\ell+b_j-1=N-m_j-1.
$$
Here $M_j\ge b_j$ and the shorter prefix already fits the clipped capacities. This forces the zero edges.

Conversely for any $(k-1)$-word in a box set $g_i(v)=x_{M,i,v_{1:r-1}}$. Overlap edges ensure consistency, and zero edges ensure liftability. Set $g_i=0$ elsewhere. Within a $k$-word's box both vertices can use that box, so the internal edge gives (1). This proves the theorem. $\square$

One may merge vertices with the same $i,p$ whenever their boxes have the same chosen abundant letter, since the overlap is then at least $L$. Thus there are at most $1+Nd^r$ vertices per charge. The edge construction can use pairwise comparisons of the finite input list. There is no need to form a graph on $k$-words. The explicit factors themselves may of course have much larger descriptions.

Each equality is a prescribed difference. Consistency means that signed edge values sum to zero around every cycle, including loops and parallel edges. Sufficiency follows by integrating along a spanning forest, fixing the zero vertex and one origin in each other component. Discard thresholds below $r$ and process the rest in decreasing order, with all tied edges included. Let $h_N$ be the largest threshold at which a contradiction first occurs in any charge, or zero if none occurs. Equivalently it is the maximum bottleneck threshold of a cycle with nonzero signed sum. Thus for $r\le k\le L$ the criterion is exactly $k>h_N$. If $h_N<L$, the least **trial range at least $r$** is $\max(r,h_N+1)$. If $h_N=L$, every such trial up to $L$ fails. This last case does not assert the finite minimum beyond $L$.

For a sequence of annihilators with fixed $r,d$, ignore the finite initial segment $N<dr$. Bounded $h_N$ is equivalent to a uniform interval bound. Necessity uses padding to a fixed trial range on all sufficiently large rings. For sufficiency choose $k=\max(r,1+\sup h_N)$ on rings with $N\ge dk$. On the finitely many others the whole ring works because $R$ kills the targets. For a fixed finite $N$ outside the compressed regime, one can also solve the full finite linear system of #484.
## 5. No connectedness requirement

For a charge $b$ let $F(w)=\sum_i F_i(w_{i:i+r-1})$ on full output words. This is the sum over one entire input class in that row, regardless of whether the class is selected. In each retained box $M$ and for each letter $a$ with $M_a\ge k$, test
$$
 F(w)=0\quad\text{whenever at most }r\text{ sites differ from }a
 \text{ and }c_j(w)\le M_j\ (j\ne a). \tag{2}
$$
There is no upper bound $M_a$ on the total number of $a$'s in the test word.

**Theorem 2.** At $k\ge r$ condition (2) for all charges is necessary for right factors on at most $k$ arbitrary sites. For an annihilator it suffices for factors on at most $\min(N,r+d(k-1)+1)$ arbitrary sites.

*Proof.* In any proposed term the row restricted to its support fits $M$, including at letter $a$ because the term uses at most $k$ sites. Necessity follows from §2 and the equality of operators.

For sufficiency use the whole ring if its size is within the stated bound. Otherwise fix the same buffer $B$ of $d(k-1)+1$ sites for all densities. Pad each density on $S$ to $S\cup B$. For every fixed output word $z$ on $B$ choose an anchor $a$ occurring at least $k$ times in $z$. Expand the padded row function for this $z$ on $S\setminus B$ as a linear combination of products
$$
 {\bf1}_{w_B=z}\prod_{s\in T}{\bf1}_{w_s=y_s},
 \quad T\subseteq S\setminus B,\qquad y_s\ne a. \tag{3}
$$
Start from the full word indicators, and replace every outside anchor indicator by one minus the sum of the other letters' indicators. Every product coming from a nonzero row is liftable on $B\cup T$. Indeed only anchor letters were dropped, and the buffer supplies at least $k\ge r\ge b_a$ of them. The original row supplied all other positive demands of $b$. Use the same unit-column lift for every occurrence of a product with the same $(z,T,y,b)$.

Subtract these lifted terms from each padded density with its expansion coefficients. The difference has zero row sums for **every** input class of the charge, by the identity on that support and the padding rule. It is already a right factor on $S\cup B$.

Collect the lifted terms over all densities. Suppose $c(z)+c(y)\le M$ for some retained box. Then $M_a\ge k$. The coefficient of (3) in their sum is
$$
 \sum_{J\subseteq T}(-1)^{|T|-|J|} F(z,y_J,a_{\rm rest}),
$$
where unspecified sites outside the buffer are filled by $a$. This is inclusion-exclusion for the indicator basis, obtained by evaluating at each partial assignment. Although the buffer may contain more than $r$ non-anchor letters, every evaluation still vanishes. Indeed on the **whole ring** the same indicator expansion about $a$ has degree at most $r$, because every original term does. Any word with non-anchor counts within $M$ is evaluated by summing coefficients on subsets of at most $r$ of its non-anchor positions. Each such coefficient is zero by inclusion-exclusion and (2), since removing non-anchor positions preserves the caps. This proves the required vanishing. A product not fitting any box already lifts to a right factor. All supports used have size at most $|B|+r$. $\square$

Let $s_N$ be the largest $M_a$ of a failed test word in (2), with zero for an empty maximum (one can restrict to $M_a\ge r$). Every family with uniformly bounded support size has bounded $s_N$. Conversely $k=\max(r,1+\sup s_N)$ gives a common size bound by Theorem 2. The two obstruction numbers use only bounded word lengths or bounded numbers of exceptions. They apply even when a different set of labels is absent in every selected occupation.

## 6. A sharp separation

Use three letters $0,1,2$ and a diagonal nearest-neighbor density $f(u,v)$ equal to $+1$ on $01,12,20$, $-1$ on their reverses and zero on equal letters. Choose
$$
 (N-q,q,0),\quad (0,N-q,q),\quad(q,0,N-q),
 \qquad q\ge1,\qquad N\ge3(q+2).
$$
The cyclic sum $R$ kills every word with at most two letters because the two opposite transitions balance. For $2\le k\le q+1$ the overlap equations of Theorem 1 identify each shared letter across the two boxes containing it. The self-loops in letter space force the vertex for each letter to be constant over sites. The three differences along $01,12,20$ would then sum to three around a cycle, impossible. At $k=q+2$ no two boxes still require agreement. On each pair separately $f$ is the difference of two vertex values, so **the least interval length is $q+2$**. Padding excludes range one. This permits unbounded sublinear as well as linear growth.

With disconnected supports, triangulate the polygon using site 1. Sum the three oriented edge scores of each triangle $(1,j,j+1)$ for $2\le j<N$. Opposite interior edges cancel. Each triangle kills every word with at most two letters, so is a right factor. For $q\ge2$ every two-letter input composition of size two is eligible. For $q=1$ every mixed pair and each repeated letter is still eligible, using the box where that letter is dominant. Thus a size-two decomposition would kill the entire symmetric sector, contradicted by a word consisting of consecutive positive runs of $0,1,2$ whose cyclic score is three. **The least cardinality is three.**

Moreover a vector lying in the selected local supports on every length-three interval is invariant under every adjacent swap, hence symmetric. Every coefficient on a word containing three different letters vanishes by permuting them into one such interval. Therefore $R$ kills the full intersection of these local supports. Testing only for extra common zero states can miss the interval obstruction.

## 7. Extensions and checks on scope

For a fixed selection the subspace of range-$r$ annihilators is obtained by linear equations on the densities. For example require each charge sum $F(w)$ to vanish whenever $c(w)-b\in K$. These equations are exactly the unnormalized target coefficients. They also admit the local Gram test of #484. At a fixed trial threshold test a real basis of Hermitian annihilators. The criterion holds for the whole subspace iff it holds on that basis by linearity. Taking the largest obstruction number over a basis works for the uniform conclusions. If the diagonal energy representative is free, impose its equations from §2 jointly with the linear graph equations or the anchor equations on the difference. Feasibility at one common $k$ on all sufficiently large rings is the corresponding uniform criterion.

As a consistency check, recover the range-$r$ result for all occupations even in a designated label when $N>2r$, already established by [Han, #278](https://github.com/OpenRSI-Foundation/physics-commons/issues/278). At any full output word with count of that label congruent to its charge component modulo two, $F$ vanishes by annihilation or because the input is impossible. Restrict each site to that label and a single other letter, chosen independently by site. On this binary cube $F$ has Walsh degree at most $r$. Multiplication by full parity sends it to degrees at least $N-r$ but equals $\pm F$ by its vanishing on one parity. Thus it is identically zero. Such cubes cover all words. Apply the zero-list transfer proof in §3 to **functions** instead of matrices, using a basis of one constant and single-letter contrasts. It gives the difference equation at $k=r$ on all words. For $b\ne0$, pick an anchor with $b_a\le0$. On every $(r-1)$-word deficient in a positive demand, the path from the all-anchor word remains deficient in that same letter, so the potential is constant along the path. The all-anchor edge makes this value site-independent. Subtract the common constant to ensure liftability. For $b=0$ no pin is required. This proves the stated recovery. For $N\le2r$ one can always take the entire ring.

The earlier finite Gram and energy tests, including the separate example requiring all $N$ sites, are in [#484](https://github.com/OpenRSI-Foundation/physics-commons/issues/484). Generalized parent Hamiltonians and restricted families are discussed by [Omiya, §§7–8](https://arxiv.org/abs/2601.11806). [O'Dea et al.](https://arxiv.org/abs/2601.14206) address energy spacing for full towers. The new claims concern the two boundedness criteria and their separation for arbitrary selections. No condition of Hermiticity on the individual right factors is imposed.
## 8. Sharp dimension and a local test for the energy image

The covariance calculation covers all finite sizes. Here is a further structural result for long chains. Fix $d\ge2$ and assume $N\ge d(4r-3)$. As the proper selection varies, the **maximum dimension of the space of attainable real energy assignments** is
$$
 \begin{cases}
 d & r=1,\\
 d(d+1)/2 & r=2,\\
 d^2 & r\ge3.
 \end{cases} \tag{4}
$$
In particular increasing a fixed interaction range past three cannot raise this maximum. This counts assignments of eigenvalues on selected vectors, with an overall shift included. It does not count Hamiltonians.

Use the real word density $f$ of §2. For each $m$ choose a letter $a$ with $m_a\ge4r-3$. For $b\ne a$ put
$$
 A_a=f(a^r),\qquad D_{ab}=\sum_{j=0}^{r-1} f(a^j b a^{r-1-j})-r A_a.
$$
Here $b$ denotes a letter. For every word $v$ of length $2r-1$ centered at $b\ne a$ with $c(v)\le m$, let $\Delta_a(v)$ be the sum of $f$ over its $r$ subwindows minus the same sum after replacing the central letter by $a$.

**Theorem 3.** The exact linear constraints for this $f$ to work are
$$
 \Delta_a(v)=D_{ab}
 \qquad\text{for all these words and all selected }m.
$$
Subject to them the assignments are precisely
$$
 E_m=N A_a+\sum_{b\ne a} m_b D_{ab}. \tag{5}
$$

*Proof.* Place $v$ and a disjoint block of $2r-1$ copies of $a$ in one word of composition $m$. This is possible as $v$ uses at most $2r-2$ anchors, all other counts fit, and the assumed length accommodates both blocks. Swap their central letters. The affected windows are disjoint between the two centers. Constancy on this class requires the energy removed to equal the isolated defect cost $D_{ab}$. Conversely replace the non-anchor letters of any word of this class one at a time by $a$. At each step the neighborhood being tested fits $m$ because all non-anchor counts only decrease, and the anchor count within the neighborhood is at most $2r-1\le m_a$. Thus every removal has exactly the prescribed cost, giving (5). This is a test on finitely many local patterns even when different occupations use different anchors.

The $d$ baselines and $d(d-1)$ defect costs give the upper bound $d^2$. At range two the only data needed are the $d$ diagonal entries and the $\binom d2$ sums $f(ab)+f(ba)$. At range one there are just $d$ letter scores. To attain the bounds choose the pure occupations $N e_a$ and, at ranges at least two, every $(N-1)e_a+e_b$ for $b\ne a$. These are proper selections under the size assumption. Each class is a cyclic orbit, so every translation-invariant diagonal sum works. For range two the pure energies recover the diagonal entries and the other energies recover all unordered sums. For range three take independent values on $aaa$ and on each $aba$ with $a\ne b$, zero elsewhere. The energies are $N f(aaa)$ and $(N-3)f(aaa)+f(aba)$, respectively. Padding gives the same independence at larger range. This proves (4). $\square$
