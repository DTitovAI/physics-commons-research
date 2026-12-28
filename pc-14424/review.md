# Internal review of PC-14424

## What is decided

At powers of two the minimum exponent over all matrices is determined by Theorem 1. At $n=1024$ the order of the constructed permanent is 1022, while $v_2(1024!)=1023$. This answers the lower divisibility question posed in [Wanless, end of §2](https://users.monash.edu.au/~iwanless/papers/wangconjLAMA.pdf#page=3). At $n=2^k$ with $k\ge10$ the deficit is $k-9$. In contrast, the known [order-512 example](https://zenodo.org/records/24733916) has excess divisibility. The difference of directions matters even if the exact valuation conjecture has already failed.

In the optical interpretation a finite valuation forces strictly positive probability for the one-particle-per-output event. The result gives this conclusion for all matrices at the orders specified in the first case of Theorem 2, and for matrices with the indicated bit at larger orders under (1). The minimum valuation does not determine the smallest absolute permanent. A zero leading bit does not prove suppression. No unconditional answer for every matrix of every order is claimed.

## Checks aimed at falsification

- **Powers of two versus general orders.** For $s>2^r$, borrowing across a long stretch of zeros can defeat a cutoff derived from powers of two. Condition (1) is used precisely here. For $s\le2^r$ we use the exact binary subtraction identity. No unrestricted extension to arbitrary multiples of 1024 is used.
- **Rational coefficients.** Keeping just the factorials of equal-size block multiplicities loses powers of two. The slot denominator also contains every $t_i!$. The implementation checks both expressions for the requisite precision. The change of falling factorials is applied to the integral pattern sum first.
- **Graph reduction.** Contractions may create low degrees. Whole graph homomorphism counts are discarded only via certified factors on a single side. The two side bounds are combined by taking their maximum. Neither a product of the two bounds nor the corresponding bound for injective maps is assumed. The case $Q=9$ gives the same leading bit as Fimeyer at 512.
- **Independent arithmetic comparisons.** A second local implementation of the slot computation used a different state encoding in C++. As a diagnostic the unreplaced falling factorials were evaluated at 14 orders from 32 to 3072. Both runs used the same mathematical expansion. The packaged Python check regenerates the required identity from scratch.
- **Switches.** An arbitrary sign switch could destroy orthogonality. The seed check verifies each Gram matrix and the mixed Gram identity directly. The optional C++ test uses the actual order-1024 rows, independently of the type-count polynomials. It also evaluates the original $X,Y$ parities using the quartet inclusion-exclusion and the pair sum before dividing by two.
- **Threshold.** The seed with a tail of order 16 gives the same odd bit as a tail of order 32. At order 512 the constant term cancels it. At order 1024 the constant term vanishes modulo the target power. The proof does not use the order-512 seed as a nonvanishing witness.
- **Signs and transpose.** Normalization can change the sign of the permanent. All conclusions are invariant under that change. The transpose has different type counts but the same bit. Direct small permanent calculations were also made at orders 4, 8 and 16.

The principal points for external review are the precision accounting in §§2–3 and the propagation of triple parity in §5. The internal checks constitute neither independent peer review nor a formal verification.
