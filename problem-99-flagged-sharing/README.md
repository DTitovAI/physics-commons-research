# Sharing counts for two PPT channels

Denis Titov · Independent researcher · Problem 99

Read the [written proof](proof.md). The dimension-eleven forward pair admits a symmetric extension to 38 receivers and has no such extension to 350. A fixed square in dimension 21 from the published source admits a three-receiver extension. Each receiver sees the same one-receiver channel, including its failure probability.

## Reproduction

Use Python 3 with its standard library, with assertions enabled. Run the following in this directory.

~~~sh
python3 -B verify.py
python3 -B crosscheck.py
python3 -B channels.py
python3 -B check_serialized.py
~~~

The first program forms success effects from Kraus matrices and tests leading minors. The second builds the maps from matrix units and tests characteristic coefficients. The third writes the full two-channel input in exact real rational coordinates; the last calculates success effects directly from that serialization. Expected outputs are [the first calculation](verification.json), [the second calculation](crosscheck.json) and [the serialized check](serialized.json).

With authorized local access to the Problem 99 participant checker, also run the command below, setting the path to your own copy.

~~~sh
python3 -I "$PROBLEM99_CHECKER" submission
~~~

The [input](submission/certificate.json) contains both dimension-eleven Choi matrices. The [participant verdict](check_output.txt) verifies PPT and trace preservation. The sharing results and nonseparable success corner are written results for post-freeze mathematical review. [Source and use of earlier results](proof.md) · [Participant package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ppt2-antidegradable)

OpenAI Codex assisted with literature comparison, mathematical derivation, exact computations and writing. The [work log](log.md) and redacted [scientific command transcript](trace/verification.jsonl) record the local checks.
