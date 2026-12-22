# Problem 54 · E6 density bound for independent D4 layers through squared dilation 5/3 by controlling near planar neighbors

**Partial result.** At minimum distance $\sqrt2$ the upper density is at most $\pi^3/(48\sqrt3)$ for full layers $b_i+B_iD_4$ over distinct planar sites if each $M_i=B_i^TB_i$ is scalar $s_i I$ with $1\le s_i\le5/3$, has trace excess over four at most $13/20$, or is diagonal with trace excess at most $9/10$. The single-fiber condition $s^2(2-s)\ge1$ ends at $(1+\sqrt5)/2$. Above this threshold there are at most three neighbors within $2/3$, and the remaining disk cuts leave enough area for the sharp bound.

The disjoint planar pieces are portions of disks cut by power bisectors. At large squared dilation the three available hole classes limit how many cuts can be close. A sharper sector estimate applies to all other cuts. The proof needs full fibers. It allows nonperiodic placements.

[Proof](proof.md) · [Sources and scope](review.md) · [Selected work log](log.md) · [Technical snapshots](trace.jsonl)

## Reproduction

From this directory run the following with the Python 3 standard library. Supply the checker from the [official Problem 54 task package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-e6-packing/tree/main/task).

```sh
python3 -I -B verify.py
python3 -I -B neighbors.py
python3 -I -B /path/to/check.py submission
```

Compare with [verified.txt](verified.txt), [neighbors.txt](neighbors.txt) and [check_output.txt](check_output.txt). Elapsed time can change. The E6 packing control has the reference density (L2, score 0). The checker tests this control only. No unrestricted theorem, formal proof of the challenge or denser example is claimed.

The technical record is a selection. It preserves intermediate notes, including an incorrect preliminary determinant comparison. The final argument in proof.md supersedes those notes.
