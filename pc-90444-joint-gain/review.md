# Scope and attempts to falsify the result

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3532) asks for efficient evaluation for every finite-dimensional input or a negative answer at that level of generality. Our counterexample defeats additivity, including on complex rational projectors. A nonadditive single-copy expression could still meet the requirements. No computational hardness conclusion is drawn.

## Scientific comparison

* [Wang and Duan](https://arxiv.org/abs/1605.00348) study the Rains bound and a related additive lower bound on the asymptotic Rains quantity. Our claim concerns the regularized rate of **exact** distillation under completely PPT-preserving maps. The nonadditivity of a bound would not settle additivity of this rate.
* The one-shot support test is given in [Regula et al., Lemma 21](https://arxiv.org/abs/1906.01648). [Zhu and Wang, v1](https://arxiv.org/abs/2608.12135v1) prove that the min-Rains relaxation can be loose even after regularization, using a rank-three example. We use their tensor witness. Our explicit rank-two family computes both optima, and a two-qubit ancillary state permits saturation of the relaxed converse on the **joint** input. This last identity proves strict superadditivity after regularization.
* The methodological link with my [earlier PC-90449 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4191) is the need to control products, especially coherences across a split. Its finite-copy estimate is not invoked. Here each matching lower bound can be tensored without a loss. A search of the problem listings and issue titles and bodies found no earlier solution for this card at comparison time. This is a limited comparison.

## Internal review

1. A product of incompatible witness types need not satisfy either constraint. The joint converse uses the positive witness for the relaxation on the star and a positive product projector on the auxiliary state. Its joint numerator is the product of the two numerators. No mixed-witness tensorization is needed.
2. The diagonal blocks alone are insufficient. In the transposed ancillary 01,10 block the relative sign forces $h(P-Z)$, whose two coherences jointly saturate the norm. The full rational check transposes both Bob indices entry by entry, without using the star norm formula.
3. The relaxed majorant is infeasible as an effect. In the rational example its largest eigenvalue is $(362/561)(1+1/\sqrt2)>1$. The test confirms that inserting the orthogonal ancillary direction repairs the ceiling while keeping the norm at $200/561$.
4. At $h=\sqrt2-1$ and $h=1$ the strict gain vanishes. The proof states strictness only in the open interval. At $9/10$ both inputs and their tensor product can be represented by complex rational projectors. The pure state is consumed. The claim compares limiting bits per pair, with the integer output dimension rounded **after** taking the block optimum.

All checks are internal. No independent assessment is claimed.
