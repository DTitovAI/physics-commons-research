# Entropy coordinates

Use bits. Let $K$ denote the closure of four-variable discrete entropy vectors. We use the standard closed convex cone theorem, also recalled in [Csirmaz, §2](https://arxiv.org/abs/2612.21228). Write $P$ for the Shannon cone. Write $ij|k$ for $I(i;j\mid k)$ and $ij$ for $I(i;j)$ when naming linear forms. Put

$$
X=AB-(AB|C)-(AB|D)-CD.
$$

Here and below this is the **negative** of the usual Ingleton expression. Put $T=ABCD$ as a set. Let $D_1,\ldots,D_{14}$ and the corresponding columns $r_i$ be as follows. The column $(S,t)$ has entries $r_i(J)=\min(|J\cap S|,t)$.

| $i$ | $D_i$ | $S$ | $t$ |
|---|---|---|---|
|1|$AB\mid C$|$ABD$|1|
|2|$AC\mid B$|$AC$|1|
|3|$BC\mid A$|$BC$|1|
|4|$AB\mid D$|$ABC$|1|
|5|$AD\mid B$|$AD$|1|
|6|$BD\mid A$|$BD$|1|
|7|$CD$|$ABCD$|1|
|8|$CD\mid A$|$ACD$|2|
|9|$CD\mid B$|$BCD$|2|
|10|$AB\mid CD$|$ABCD$|3|
|11–14|$H(i\mid T\setminus\{i\})$ for $i=A,B,C,D$ respectively|$\{i\}$|1|

Use $v$ with singletons 2, pairs 3 except $h(CD)=4$, larger sets 4. For this last notation $h(CD)$ is the entropy coordinate of the set. Every $D_i$ is nonnegative on $P$. Direct substitution gives

$$
X(v)=1,\quad D_i(v)=0,\quad X(r_j)=0,\quad D_i(r_j)=\delta_{ij}.
$$

Thus, on the whole ambient space,
$$
h=X(h)v+\sum_{i=1}^{14}D_i(h)r_i. \tag{B}
$$

These are the familiar Ingleton cone coordinates, including the four modular directions. Compare [Matúš and Csirmaz, equation (10)](https://arxiv.org/abs/1310.5957) with $i,j=C,D$. We spell them out to make the calculations independent of index conventions.

Each $r_i$ is entropic. Give the variables in $S$ identical fair bits for rank one. For rank $t=|S|-1$ use $t$ independent bits and their parity. Other variables are constant. The vector $v$ is a polymatroid. To check diminishing returns, the first element adds two units. Given a singleton the next adds one, or two on completing $CD$. Given a pair the next adds one, or zero after $CD$. Given three it adds zero. These rules also show monotonicity. The attached arithmetic check verifies the coordinate identities and all local inequalities.
