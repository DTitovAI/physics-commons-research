# Internal mathematical checks

## Match to the question

The requested inequality is for a window in a limiting law, with a constant independent of side length. Sections 2–3 deal only with isolated windows. Sections 4–5 do the transfer to the bulk before taking the window large. Translation invariance and the expected one-site density follow from the common box limit and whole-box convergence. Markov's inequality then handles all remaining small lengths using the strict density excess.

We follow the meaning of the limit in Levine and Silvestri, Conjectures 13 and 20, using just box exhaustions. Convergence of one centered sequence in the recurrent dimensions would by itself leave a gap in the row argument. No claim about existence of the common law is made. A spatially averaged subsequential limit satisfies the same bounds by a separate averaging argument.

## Attempts to break the proof

1. Cutting edges gives stochastic order only for total mass. It is used to compare an isolated large cube to independent subcubes with a possible remainder. It gives no direct comparison for a prescribed bulk window. For the latter the upper bound is obtained with Shmalo's determinant inequality, valid for each event.
2. The unknown whole-box convergence rate cannot pay an arbitrary surface factor per block. The trace through a collar leaves only loops visiting both the core and a gap. Their cost per cell is bounded independently of the cell size once the relative collar width is fixed. Choose the width fraction first, a single large cell size next, and then send the host size to infinity. Separate one-sided stochastic comparisons suffice.
3. In two dimensions the first determinant factor of a window can grow with its distance from an absorbing site. A lone central window therefore does not give a uniform bound. Use a subset of row windows. The deleted anchors have gaps of bounded total length in units of the side. Their cost is logarithmic by the Fourier estimate. A boundary can be deleted in connected order even at sides one and two. The factor retained after the union bound is polynomial in the logarithm of the inverse isolated probability, up to surface cost. In one dimension the argument gives only a half-rate bound.
4. The isolated exponential rate exists by a tiling inequality including singletons. Strict positivity uses fixed upper deviations. The immediate-sleep outcome ensures a finite rate even for full occupancy.
5. The lower comparison inside a larger domain requires keeping exactly one active per window site in reserve. Moving only excess is legal. The second stage uses independent unused instructions. A completely full isolated outcome entails zero exports by conservation. When holes are allowed this reasoning can fail, so equality of the bulk and isolated rates is asserted only at full occupancy in dimensions at least two.

## Reproduction and attribution

The rational program computes the complete absorption law from one active at every site. It eliminates transient states for the two vertex orders. It checks the determinant comparison pattern by pattern and the total-mass and full-window comparisons over every proper nonempty subset at three sleep probabilities. The grids are paths of lengths 2, 3 and 4 and a two-by-two square. These finite checks do not approximate a bulk limiting probability.

The qualitative inequality combines earlier results of Shmalo. His determinant paper already gives the line and a neighborhood of full density. His later concentration argument supplies the missing isolated upper tail, once applied with the assumed stationary density. The proposed additions are the planar transfer without a loss in the volume exponent, the variational formula using the comparison in PC-10344, and the matching full-window exponent. Independent review of the proof and the division of credit is requested.
