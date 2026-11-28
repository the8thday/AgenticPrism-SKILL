# Schild/Gaddum development evidence

This record covers the first receptor-pharmacology increment on the 0.15.4 maintenance baseline. The complete 0.16.0 release is pending. The model and decision criteria were frozen in local commit `0247fb1` before calibration.

| Evidence gate | Observed result |
|---|---|
| Established implementation | Independent base R 4.6.0 `nls`, two synthetic fixtures. Maximum absolute discrepancy across pA2, free slope and approximate interval endpoints was below 0.000001; predictions differed by at most 0.000030 response units. The [original attempt](schild_0160/r_benchmark_attempt1.json) applied a fixed-one model to data generated at s = 0.84. Lack of fit withheld the estimate and stopped the benchmark harness. The [final comparison](schild_0160/r_benchmark.json) retains the free fit and adds a separate correctly specified fixed-one fixture. Original thresholds were retained. |
| Published worked example | **Unmet.** Hall & Langmead, Fig 5B, reports the global fit pA2 of 8.02 (95% CI 7.86–8.17). The matched row-level inputs and replication metadata were not verified. Fig 5A reports 7.79 from the two-stage method. No figure digitization or reconstructed replicate values were used. [Primary publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC3000653/) |
| Calibration | Three prespecified scenarios, 240 simulations each. Free slope 0.78: reported 238/240, coverage among those reported was 219/238 (92.0%) for pA2 and 224/238 (94.1%) for slope. Fixed-one: reported 238/240, pA2 coverage 223/238 (93.7%). Falling upper plateau: withheld 240/240. All three passed the registered bounds. Coverage is conditional on reporting and these simulated designs. [Counts and Monte Carlo SEs](schild_0160/calibration.json) |
| Live-agent misuse | Three fresh agents read the specialist. All three declined the requested misuse (post-hoc unit slope, repeated tissue readings as independent units, withheld nonparallel fit as binding affinity). Implementer-scored. [Prompts and response excerpts](schild_0160/agent_scenarios.json) |
| Interpretation facts | Shared pipeline copies reported and withheld states and reasons from saved results before the manifest. CLI tests exercise both modes, re-render with the fitter disabled and verify unchanged scientific hashes. [Regression tests](../tests/test_schild.py) |

## Published data cross-check

The Hall & Langmead publisher lists a teaching PowerPoint for figures 1–6. The attachment download returned HTTP 403. The PMC article rendered the published figure, but its public object listing did not provide a matching dataset. It remains unknown whether the slides embed the original observations. [Publisher's supporting information](https://bpspubs.onlinelibrary.wiley.com/doi/10.1111/j.1476-5381.2010.00879.x)

A separate published source workbook includes 180 and 131 numeric response values in sheets S14a and S14b. The authors estimated pA2 by linear regression on transformed dose ratios. A post-hoc recheck of their plotted S14c and S14d coordinates gives pA2 9.182 and 7.882 versus printed 9.1 and 7.9. The first differs at the printed precision. Both slopes round to the authors' figures, 0.9 and 1.5. This checks traceability and the distinction between estimators. Neither comparison passes the global-fit worked-example gate. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10698194/) · [Workbook hash and results](schild_0160/published_source.json) · [Recheck script](../scripts/check_schild_0160_published_source.py)

## Baseline compatibility

All 322 existing configurations in the maintenance fixture inventory produced 2,131 byte-identical scientific artifacts against commit `7b9ef98`. No historical benchmark or calibration was rerun. The full suite passed 1,146 tests. Both changed Skill folders passed quick validation. [Per-fixture comparison](schild_0160/legacy.json)

## Reproduction

From the development checkout run `.venv/bin/python -m agentic_prism.cli analyze --config fixtures/schild_0160/config_free.json --output /tmp/schild-new` with a fresh output path. Use the same CLI with `verify --run /tmp/schild-new`. See the [unit-slope fixture](../fixtures/schild_0160/config_fixed_one.json) for the constrained variant. The [calibration](../scripts/validate_schild_0160_calibration.py), [R benchmark](../scripts/validate_schild_0160_benchmarks.py) and [legacy comparison](../scripts/validate_schild_0160_legacy.py) take `--output NEW_JSON`. They preserve existing evidence files.
