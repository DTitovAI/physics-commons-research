# Extinction at rate 79/50 for the nearest-neighbour contact process

## Result

Use recovery rate one and rate $\lambda$ **per occupied neighbour** on $\mathbb Z$. Start with a single occupied site at zero. Write $A_t$ for the occupied set. Then

$$
\lambda_c\ \ge\ \frac{79}{50}=1.58.
$$

In fact for $0\le\lambda\le79/50$,

$$
\mathbb P(A_t\ne\varnothing)\le
2\exp(512\cdot10^{-12}-2\cdot10^{-16}t).
$$

The constants in this auxiliary tail bound are deliberately loose. We also locate a limitation of the particular filled-tail comparison below. With at most 25 remembered sites behind the edge its mean right edge grows at a strictly positive linear rate for every $\lambda\ge1.581$. In particular no bounded additive correction can certify nonpositive drift at 1.60 for that comparison.

This is partial progress on [PC-90615](https://openrsi.foundation/openrsi-physics/commons/p/PC-090615/). The lower target 1.60 and upper target 1.90 remain open here. The card cites [Sudbury (2001)](https://doi.org/10.1239/jap/1011994194) for 1.5517, and [Yue Ma's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4912) reports a floating-point pilot near 1.5627. Finite-window comparison and a drift test are existing ideas. The result here uses a 25-site correction with an exhaustive integer certificate, including the opposite sign for a second parameter.

## 1. A right-edge upper process

In the Poisson graphical construction use a death clock of rate one at each site and arrow clocks of rate $\lambda$ on each oriented nearest-neighbour edge. Couple the process from the origin to an upper process starting from the full nonpositive half-line. At every time let $R$ be its rightmost occupied site, keep the $n$ individual bits $s_i$ at $R-i$, $1\le i\le n$, and maintain every site strictly to the left of $R-n$ occupied. Here $s_0=s_{n+1}=1$ by convention. On a clock update apply the ordinary rule, then fill the tail according to the new rightmost position.

Only finitely many clocks matter in each state. More formally, at a change of the window use the future Poisson increments on the new finite list of clocks, including arrows from the first forced occupied site into the window. The total rate is uniformly bounded for fixed $n,\lambda$. One can ignore clocks wholly within the forced tail, since applying their updates and filling it again leaves the state unchanged. The joint construction with the process from the origin is nonexplosive, as ordinary growth from finite data is bounded by a pure birth process of linear rate.

Ordinary updates preserve inclusion. Tail filling only adds particles. Thus $A_t$ is a subset of the upper process. For a second upper process with a shorter window and larger initial set the same coupling preserves inclusion of the longer-window process. Indeed after an ordinary update its right edge is at least as far right for the larger set, and its forced tail extends at least as far right. This argument also covers death of an edge that is shared by both sets.

The nontrivial updates, including those that move the edge without changing the word, are as follows.

* An advance has rate $\lambda$, increment $+1$ and new word $u=(1,s_1,\ldots,s_{n-1})$.
* An edge death has rate 1. Set $j=\min\{i\ge1:s_i=1\}$, with all $s_i=1$ for $i>n$. The increment is $-j$, with new word $d_i=s_{i+j}$.
* Each occupied site in the word flips to zero at rate 1. Each zero flips to one at rate $\lambda(s_{i-1}+s_{i+1})$. These flips leave $R$ fixed.

The transition law is the same in the spatially reflected description of a lower bound on the leftmost occupied position.

## 2. Finite certificate

Take $n=25$, $Q=10^9$. Denote a word with bit $i$ toggled by $s^{(i)}$. The certificate constructs integer values $f_s$, $|f_s|\le256Q$. Define
$$
\begin{aligned}
a_s&=Q+f_u-f_s+\sum_{i:s_i=0}(s_{i-1}+s_{i+1})(f_{s^{(i)}}-f_s),\\
b_s&=-jQ+f_d-f_s+\sum_{i:s_i=1}(f_{s^{(i)}}-f_s).
\end{aligned}
$$
Then the generator of $Y=R+f_s/Q$ is $(\lambda a_s+b_s)/Q$. The finite statement verified by [edge.cpp](edge.cpp) is
$$
\begin{aligned}
a_s &>0,\\
158 a_s+100 b_s&\le -40\,000\,000,\\
1581 a_s+1000 b_s&\ge 400\,000\,000
\end{aligned}\qquad(0\le s<33\,554\,432). \tag{1}
$$

The scale factors are different in the two rows. After division by $100Q$ and $1000Q$ respectively, the two bounds are $-1/2500$ and $+1/2500$.

### Reproducing the finite statement

Run the companion [check.py](check.py) with Python 3 and a C++17 compiler (Clang or GCC). The complete expected output is in [checks.txt](checks.txt). The implementation generates the vector on demand to avoid distributing a large binary object. Allow about 2 GiB of available memory plus compiler and system overhead. The verifier consumes just the integer vector. The method of generating it can be replaced.

For discovery, let $L$ be the generator on words at 1.58, and solve approximately for a constant $c$ and a real vector $g$ pinned to zero at the full word,
$$
c-Lg=1.58-j.
$$
The unneeded coordinate of $g$ stores $c$ during a matrix-free BiCGSTAB solve. The right side includes edge increments even for self-transitions of the word. The numerical generator in the source uses separate masks for incoming arrows from each side, so two arrows to an isolated vacancy contribute twice. It resets the pinned coordinate to zero before conversion. Rounding $Qg$ supplies a trial $f$. No convergence claim for the floating method is used in (1).

The function verify checks the size and range of **all** entries before forming any differences. Bit zero encodes $s_1$. The new word on advance is a left shift inserting a one, masked to 25 bits. On retreat the integer is first extended by ones through bit 63 and shifted right by $j\le26$. The low 25 bits are exactly the new word. In particular $s=0$ retreats by 26 and becomes full. Each word then has a separate loop over its 25 sites using the two boundary conventions. The maximum of the second left side in (1), minimum of the third and minimum of the first suffice. All acceptance tests after vector generation are exact integer comparisons. For example $|a_s|\le Q+51\cdot512Q$ and $|b_s|\le26Q+26\cdot512Q$. Even $1581|a_s|+1000|b_s|$ is below $6\cdot10^{16}$, well inside the signed 64-bit range. Unsigned shifts in the integer test use at most 26 places on words of at least 32 bits or on the 64-bit extension.

## 3. Extinction and the scope of the reverse inequality

For $0\le\lambda\le1.58$ the first two rows of (1) give drift at most $-1/2500$ uniformly. Every jump of $Y$ has magnitude at most 538. The total rate is at most $26+51\lambda<110$. For $\beta=10^{-12}$, use $e^x\le1+x+x^2$ for $|x|\le1$. Thus
$$
\frac{\mathcal L e^{\beta Y}}{e^{\beta Y}}
\le -\frac{\beta}{2500}+110\cdot 538^2\beta^2
\le -2\cdot10^{-16}.
$$
Stopping on finite position intervals and then applying Fatou's lemma gives $\mathbb E e^{\beta Y_t}\le e^{\beta Y_0-2\cdot10^{-16}t}$. Since $R_0=0$ and the correction has magnitude at most 256, $\mathbb P(R_t\ge0)\le\exp(512\beta-2\cdot10^{-16}t)$. Use the reflected construction for occupation on the other half-line and take a union bound. The asserted decay follows, hence extinction. Independence of the two upper constructions is unnecessary.

For $\lambda\ge1.581$ the first and third rows in (1) give the reverse drift $+1/2500$ or larger. With half-line initial data, bounded rates at each fixed $\lambda$ and bounded jumps justify taking expectations. Thus $\mathbb E R_t\ge t/2500-512$. By the nesting in §1 the same lower bound holds for every shorter filled-tail window. If $R$ plus a bounded correction had nonpositive drift everywhere for such a window, its expected position would stay bounded above, a contradiction. This rules out that comparison at the requested 1.60. An upper process moving right gives no survival conclusion for the original process.
