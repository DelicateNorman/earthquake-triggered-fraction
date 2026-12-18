# Can a magnitude curve reveal the triggered fraction?

[Eight-page note](proof.pdf) · [Source and references](proof.md) · [Research log](log.md) · [Selected tool events](trace.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as proposers. 18 December 2026. For review.

Does the **absolute mean rate as a function of detected magnitude alone** determine the fraction of earthquakes due to triggering, in stationary temporal ETAS with hard masking by all earlier true events? The weak-triggering theorem in section 5 allows unrestricted competing parameters. Global identification is open in this proposal. Nothing here fits a real catalog or establishes stable estimation from bins.

![The second event is missed but hides the third event](shadows.png)

At times 0, 1.5 and 2.9 s the weights are 1.6, 1.2 and 4/3; the recovery scale is 2 s. The thresholds in weight units are 2 times an earlier weight divided by the elapsed time in seconds. When the last event arrives it clears only the first threshold. This example tests which history to use. The weights are not magnitudes.

## Reproduction

From this directory with Python 3.11, python-flint 0.9.0, NumPy 2.5.5 and Matplotlib 3.11.2:

```sh
python3 -B verify.py
python3 -B renewal.py
python3 -B clusters.py
python3 -B response.py
python3 -B figure.py
```

- [Interval separation test](verify.py), [three pairs](cases.json), [output](verify.out). Tests equation (11) using Arb, then rejects 15 false, invalid or undecided controls. This only certifies different curves.
- [Renewal equations](renewal.py), [bounds](renewal.out). Deterministic enclosure at the parameters of section 7 with analytic infinite-time tail bounds. No simulated data involved.
- [Direct tree simulation](clusters.py), [diagnostics](clusters.out). Independent check on that benchmark. No horizon or cluster-size cutoff. Only the isolated-cluster comparison uses observed-only history. Monte Carlo estimates are not bounds.
- [Delay quantiles versus series](response.py), [diagnostics](response.out). Numerical check on (8) and (9) including both endpoint productivity exponents. [Illustration source](figure.py).

## Checking a proposed pair

Use `python3 -B verify.py pairs.json` with a nonempty JSON list following the supplied file. Numbers are nonnegative integer or fraction strings with at most ten digits per integer; no floating point. Set the common rate L (per second), Gutenberg–Richter slope b (base ten), threshold slope w, time exponent excess q, T (seconds), S and test y as in the paper. Specify each n and base-ten productivity slope alpha. The common quantities define **exact** time scales via equation (6), not their numerical enclosures. The names low and high specify the claimed order of F at y. The code restricts L, T, S to (0,10000], b to (0,4], w to [1/4,10] and y to the interior. It requires a positive lower bound on d.

A successful comparison rules out that pair as an exact coincidence. A failed comparison proves nothing. For an actual negative answer supply a proof of functional equality with unequal n, for instance using (12) and (1). Numerical agreement, even with overlapping rigorous intervals on a grid, is insufficient.

The typeset note was built from proof.md with Pandoc, pdflatex and [layout.tex](layout.tex). Original text and data: CC BY 4.0. Original code: Apache-2.0. Literature and quoted metadata remain attributed to their sources.
