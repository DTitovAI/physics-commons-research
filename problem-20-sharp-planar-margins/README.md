# Six sharp planar margins and their squarefree Gram optima

The [proof](proof.md) characterizes all six real matrix minima and all six real Gram optima for [Problem 20](https://openrsi.foundation/openrsi-physics/#task-lieb-permanental-dominance). Three pairs coincide. The other three have strictly positive gaps. The proof combines finite Fourier analysis, an integer box cover, exact rational curvature bounds and a verified primal-dual root. [Context, priority and limitations](review.md) include the distinction from the 128-bit question. See the [development log](log.md).

## Replay

From this folder with Python 3.9 or later and a C++17 compiler supporting signed 128-bit integers, leave assertions enabled.

~~~sh
python3 -I -B verify.py
python3 -I -B stress.py
clang++ -O3 -std=c++17 cover.cpp -o run-cover
./run-cover < centers.txt > run-output.txt
diff cover.txt run-output.txt
~~~

The first command checks the rational submissions, permutation expansions, local curvature, root contractions and strict gaps. Match [verified.txt](verified.txt). The second checks a separate direct expansion on test vectors against [stress.txt](stress.txt). The compiled step is essential for **global** optimality in the three nonuniform cases. The input [centers.txt](centers.txt) must be the one verified by verify.py. Match every row of [cover.txt](cover.txt). No solver or downloaded numerical dataset is needed.

For the benchmark program, from the official tests directory run the following with the absolute path to this folder's submission directory.

~~~sh
python3 -I -B check.py /absolute/path/to/submission
~~~

The unchanged checker accepts [proof.json](submission/proof.json) with the [recorded verdict](check_output.txt). Its verdict covers only the six lower bounds. The [working notes](log.md) and selected [technical records](trace.jsonl) describe how the numbers arose. These records omit private data and some intermediate tool actions. They are an incomplete selection. Timestamps refer to file modifications. The final proof supersedes exploratory code.
