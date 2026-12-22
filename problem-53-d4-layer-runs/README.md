# Problem 53 · D5 density bound for independent D4 layers through squared dilation two, including vanishing individual gap

**Partial result.** At minimum separation $\sqrt2$ the upper density is at most $\pi^2/(15\sqrt2)$ for layers $b_i+B_iD_4$ at distinct heights if each $M_i=B_i^TB_i$ independently satisfies one of three conditions. These are $M_i=s_i I$ with $1\le s_i\le2$, trace excess over four at most $37/50$, or diagonal metric with trace excess at most $5/2$. At $s_i=2$ an individual layer gives zero lower bound on the height gap, but rounding to hole classes controls runs of layers and both ends of each run.

A run of five layers would repeat a color in the four-element quotient. The difficulty is a short run at a boundary. A tight run end with four colors uses the cross cells of the scaled dual lattice. Three colors force the next layer close to the fourth, and a second layer would violate separation. The proof requires distinct heights, including at squared dilation two.

[Proof](proof.md) · [Sources and scope](review.md) · [Selected work log](log.md) · [Technical snapshots](trace.jsonl)

## Reproduction

From this directory run the following with the Python 3 standard library. Supply the checker from the [official Problem 53 task package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-d5-packing/tree/main/task).

```sh
python3 -I -B verify.py
python3 -I -B neighbors.py
python3 -I -B /path/to/check.py submission
```

Compare with [verified.txt](verified.txt), [neighbors.txt](neighbors.txt) and [check_output.txt](check_output.txt). Elapsed time can change. The D5 control matches the reference density (L2, score 0). The checker tests this control only. The partial exclusion is a mathematical argument. No strictly denser packing is claimed.

The technical record is a selection. It preserves intermediate notes, including an incorrect preliminary determinant comparison. The final argument in proof.md supersedes those notes.
