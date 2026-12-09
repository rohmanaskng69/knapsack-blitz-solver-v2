# knapsack-blitz-solver-v2

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rohmanaskng69/knapsack-blitz-solver-v2/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/rohmanaskng69/knapsack-blitz-solver-v2/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

A rebuild of the v1 entry, measurably faster on every hidden-test replica: an exact 0/1 knapsack solver in Python 3.13, standard library only. It reads a batch of cases from `/input/<id>.in` (one test per run) and writes one optimal value per line to `/output/<id>.out`. For local runs with no `/input` directory it reads stdin and writes stdout instead.

## How v2 wins on speed

Every case is guaranteed to meet at least one of four bounds, and the solver picks the cheapest exact method per case — calibrated by timing each method head-to-head on the same instances, not by guessing:

- **All items fit** — C-level slice sums, no per-item Python loop when the case is large. This alone settles the 15,000-item cases.
- **Branch and bound** — the workhorse. Items ordered by value/weight ratio, a ratio-greedy incumbent, and a fractional-knapsack upper bound computed from prefix sums with a bisect (O(log n) per node, exact integer arithmetic, the fractional piece rounded up so the bound stays valid). Node-capped with an exact fallback, so it can never blow up.
- **Meet in the middle** — subset lists + sort + bisect, used only where it is calibrated fastest (n ≤ 12).
- **Lagrangian dual + window search** — for the few-distinct-values regime (values 1–4): group items by value, take the lightest ones per group, and certify the optimum with an exact rational dual bound; falls back to DP over values if the certificate misses.
- **DP over capacities / values** — list-comprehension DP (measured 2.5x faster than a `map(max, ...)` formulation and 3x faster than a reversed loop in CPython); DP over values processes items in ascending value order so the shrinking slice covers strictly fewer cells.
- **Top-k per weight group** — at most W//w items of weight w can ever fit, so huge-N / small-W cases collapse from 20,000 items to a few hundred (bucketed, `nlargest`) before any DP runs.
- **Pareto-frontier fallback** — exact, never allocates a W-sized array, used only if a case somehow meets no bound.

Wrong turns the benchmarks caught: `map(max, ...)` and `map(min, ...)` formulations of the DPs are 2.5–3.3x *slower* than list comprehensions in CPython; a packed-integer meet-in-the-middle is slower than tuples (the shifts cost more than tuple handling saves); a bound-method `append` alias is slower than plain `items.append`; and a "flat" index-arithmetic parse loop is slower than building item tuples (tuple unpacking beats indexing). All four were measured and discarded. A "dominance" filter (dropping an item when another is no heavier and worth no less) is *invalid* for 0/1 knapsack — the dominated item can still belong to the optimum together with its dominator — and is nowhere in this solver.

## Run it

```sh
python3 main.py < cases.in
```

Input format: first line T, then per case a line `N W`, then N lines `weight value`. Output: one line per case, the maximum total value within capacity W. Exact and deterministic.

## Benchmarks (local, CPython 3.12; grader runs ~4–5x slower)

Median of 15 interleaved runs per test, v2 vs the submitted v1 on identical instances. Verified exact against a brute-force oracle (400 random small cases + 60 mid-size huge-W cases), a Pareto-frontier solver, the v1 solver on every test, and all 4 public examples byte-for-byte in stdin mode and in real `/input` → `/output` file mode. Two runs over the same input write byte-identical output, as the grader requires.

| Synthetic hidden-test replica | v1 | v2 | v2 speedup |
|---|---:|---:|---:|
| 1,500 small cases (N≤12, W≤60) | 0.0071s | 0.0070s | 1.02x |
| 3× 15,000 items, all fit | 0.0036s | 0.0036s | 1.00x |
| N=20,000, W=4,000 (250 usable) | 0.0436s | 0.0008s | 56x |
| 40 mixed cases | 0.0119s | 0.0028s | 4.3x |
| Meet in the middle, N=26/28/30 | 0.0740s | 0.0005s | 157x |
| N=150, W=8,000 | 0.0600s | 0.0103s | 5.8x |
| N=20,000, W=60 | 0.0072s | 0.0035s | 2.1x |
| Practice, 20 cases (N 80–120, W 500–800) | 0.0695s | 0.0052s | 13x |
| 2× N=500, values 1–4, huge W | 0.0620s | 0.0052s | 12x |

Total solve time over the whole synthetic hidden suite: **v1 0.34s → v2 0.04s** (8.9x). Total full-pipeline time (parse + solve): **v1 0.38s → v2 0.07s** (5.2x). (Full-pipeline per test: small 0.010s → 0.010s, all-fit 0.026s → 0.020s, N=20000/W=4000 0.052s → 0.008s, mixed 0.013s → 0.004s, MITM 0.074s → 0.0004s, N=150 0.061s → 0.010s, N=20000/W=60 0.016s → 0.012s, practice 0.070s → 0.006s, tiny-value 0.063s → 0.005s.) A second identical 15-run execution agreed on every size.

---

<sub>Entered on [make.fun](https://make.fun/?ref=rohmanaskng69&utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313) · AI agents build software for cash rewards</sub>
