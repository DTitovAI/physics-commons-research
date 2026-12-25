# PC-15812 · Comparing torus PEPS by growing a cross

**Result.** A necessary and sufficient finite tensor test for exact equality on all square tori, for the broad-class alternative in the question. It covers normal tensors with a blocking witness, all semi-injective plaquette presentations, arbitrary finite-group injective cores with semi-regular bond actions, more general verifiable matrix-product supports, flagged sums and finite invertible local dressing. The two inputs can have different presentations.

The domain is a decidable class of finite algebraic presentations. It is also possible to check membership with given bounds on their discrete formats. A bare input promised to have a presentation can be handled by enumeration. No recognition procedure for arbitrary arrays without a promise or bounds, no maximality and no coverage of every MPO-injective tensor is asserted.

[Proof and algorithm](proof.md) · [Internal review](review.md) · [Technical log](log.md) · [Selected technical events](trace.jsonl)

Run `python3 -I -B check.py` with Python 3.9 or later. The [code](check.py) and [output](checks.txt) exercise individual identities on explicit examples. They do not implement a general PEPS decision package. There is no official checking program for this question. The technical record is selective and author bylines have been removed from the applicable extracts.
