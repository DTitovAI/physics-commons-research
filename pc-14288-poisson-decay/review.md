# Scope and internal checks for PC-14288

The target is the supremum at each radius, with dimension fixed before taking the large-radius limit. The constants in the upper bound are independent of the packing law. Only Sections 2–5 are needed for decay. The two-sided order on the plane also uses Sections 6 and 7.

## Attempts to break the upper bound

- A weak limit need not preserve a discontinuous observation of centers. The transfer of the entropy inequality uses continuity partitions for the limit law first. Geometric exclusion is used only under that law.
- Independent input for the discrete subgroup does not require finite covolume. The input at one vertex can be an entire configuration on a fundamental domain.
- The two endpoint labels need not agree. They must each recover the same internal oriented edge, or the same blank. If an endpoint belongs to a different translate, its label cannot point back along an internal edge by disjointness.
- A long line in the tree would concentrate all edges on one generator. The balanced-color assumption prevents this failure. The script checks the coefficient inequality on 4,253 triples and includes a line as a failing control.
- Using one length scale repeatedly loses the strict growth gain with the distance estimate (6). The block permutations give distinct words because the absolute index differences recover each scale. The distance bound applies to prefixes even if actual displacement is not monotone.
- In the sharper planar argument, cutting off matrices by norm could disconnect a tree. The four regions prove strict decrease on deleting either outer letter. The script independently constructs matrices from coprime columns, checks membership, and checks both color counts and norm increase along every sampled edge. At squared norm at most 9,000 it finds 4,421 vertices.

## Attempts to break the lower bound

The exterior may remove most of the available volume, and points in it are not independent. The two inequalities for the same conditional volume use the partition function and the insertion identity, respectively. The loss is bounded by an integral over the full ball, with no independence assumption. The activity is allowed to depend on the radius. The source Poisson intensity is fixed throughout. Section 7 gives the link between that source and the finite-time processes in the cited existence theorem. The script checks the midpoint formula on 80 triples. It does not test the existence theorem or any infinite-volume limit.

The shared entropy argument with PC-14289 is identified explicitly. No result about arbitrary invariant laws follows. A mathematical review of the orbit count, weak-limit passage and Gibbs application is requested.
