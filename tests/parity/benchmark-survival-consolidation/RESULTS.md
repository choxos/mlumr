# Survival consolidation: timing results

Written by `judge.R` on 2026-12-12 20:56 from `results/`.

## Fits: study

Plan: 2 block(s) per fixture, eight runs each, on 26 fixtures, 200 warmup and 200 sampling iterations.

Runs finished: 416 of 416; failed attempts: 0; complete fixture blocks: 52.

Pooled by mixed model (singular fit: the fixture variance is estimated as zero).

| ratio | estimate_and_95_percent_interval |
| --- | --- |
| q = r / c | 1.0085 (0.9949 to 1.0223) |
| r = new / old | 1.0177 (1.0122 to 1.0232) |
| c = base2 / base1 | 1.0091 (0.9976 to 1.0207) |

Residual (within-fixture) SD of log q: 0.0500; between-fixture SD: 0.0000.

Blocks in which old and new took the same leapfrog steps: 51 of 52; base1 and base2: 52 of 52.

**Verdict:** meets the bar: q = 1.0085, upper limit 1.0223 <= 1.03.

Runs whose end load exceeded 6: 16.
Without them (51 blocks): q = 1.0143 (1.0074 to 1.0212), c = 1.0043 (0.9984 to 1.0102); verdict: meets the bar: q = 1.0143, upper limit 1.0212 <= 1.03.

Per fixture (q with its own 95 percent interval):

| fixture | blocks | q | lower | upper | r | c | old_ms_per_gradient |
| --- | --- | --- | --- | --- | --- | --- | --- |
| exponential_aft_relaxed | 2 | 1.0480 | 0.9778 | 1.1232 | 1.0288 | 0.9817 | 2.267 |
| exponential_aft_spfa | 2 | 1.0151 | 0.9471 | 1.0879 | 1.0078 | 0.9928 | 2.514 |
| exponential_relaxed | 2 | 1.0435 | 0.9736 | 1.1183 | 1.0459 | 1.0024 | 2.199 |
| exponential_spfa | 2 | 0.9855 | 0.9195 | 1.0562 | 1.0162 | 1.0312 | 2.222 |
| gamma_relaxed | 2 | 1.0179 | 0.9498 | 1.0909 | 1.0258 | 1.0077 | 6.639 |
| gamma_spfa | 2 | 1.0278 | 0.9590 | 1.1015 | 1.0315 | 1.0037 | 7.263 |
| gengamma_relaxed | 2 | 0.9879 | 0.9218 | 1.0588 | 1.0120 | 1.0244 | 6.975 |
| gengamma_spfa | 2 | 0.9889 | 0.9227 | 1.0598 | 1.0118 | 1.0232 | 8.907 |
| gompertz_relaxed | 2 | 1.0041 | 0.9369 | 1.0761 | 1.0134 | 1.0092 | 3.877 |
| gompertz_spfa | 2 | 1.0133 | 0.9455 | 1.0860 | 1.0227 | 1.0092 | 4.075 |
| loglogistic_relaxed | 2 | 1.0289 | 0.9600 | 1.1027 | 1.0171 | 0.9885 | 2.822 |
| loglogistic_spfa | 2 | 1.0013 | 0.9343 | 1.0731 | 0.9963 | 0.9950 | 3.371 |
| lognormal_relaxed | 2 | 1.0219 | 0.9535 | 1.0952 | 1.0297 | 1.0077 | 3.567 |
| lognormal_spfa | 2 | 0.8720 | 0.8136 | 0.9345 | 0.9982 | 1.1448 | 4.704 |
| mspline_relaxed | 2 | 1.0055 | 0.9382 | 1.0776 | 0.9977 | 0.9922 | 1.447 |
| mspline_spfa | 2 | 1.0087 | 0.9412 | 1.0811 | 0.9998 | 0.9912 | 1.461 |
| mspline_spfa_none | 2 | 1.0135 | 0.9457 | 1.0863 | 1.0144 | 1.0008 | 1.447 |
| pexp_relaxed | 2 | 0.9926 | 0.9262 | 1.0638 | 0.9945 | 1.0019 | 1.472 |
| pexp_spfa | 2 | 1.0220 | 0.9536 | 1.0953 | 1.0197 | 0.9978 | 1.465 |
| pexp_spfa_interval | 2 | 1.0188 | 0.9506 | 1.0919 | 1.0087 | 0.9901 | 1.672 |
| weibull_aft_relaxed | 2 | 1.0332 | 0.9640 | 1.1073 | 1.0335 | 1.0003 | 3.122 |
| weibull_aft_spfa | 2 | 1.0091 | 0.9415 | 1.0815 | 1.0262 | 1.0169 | 3.580 |
| weibull_relaxed | 2 | 1.0359 | 0.9666 | 1.1102 | 1.0477 | 1.0113 | 2.932 |
| weibull_spfa | 2 | 1.0163 | 0.9483 | 1.0892 | 1.0225 | 1.0061 | 3.457 |
| weibull_spfa_entry | 2 | 1.0125 | 0.9447 | 1.0851 | 1.0294 | 1.0167 | 3.999 |
| weibull_spfa_none | 2 | 1.0106 | 0.9430 | 1.0831 | 1.0107 | 1.0001 | 3.474 |

## Fits: pilot

Plan: 6 block(s) per fixture, eight runs each, on 4 fixtures, 200 warmup and 200 sampling iterations.

Runs finished: 186 of 192; failed attempts: 6; complete fixture blocks: 23.

**Partial results.** Not every planned run has finished; every number below is provisional.

Pooled by mixed model.

| ratio | estimate_and_95_percent_interval |
| --- | --- |
| q = r / c | 1.0120 (1.0016 to 1.0225) |
| r = new / old | 1.0142 (1.0063 to 1.0222) |
| c = base2 / base1 | 1.0021 (0.9980 to 1.0062) |

Residual (within-fixture) SD of log q: 0.0163; between-fixture SD: 0.0081.

Blocks in which old and new took the same leapfrog steps: 23 of 23; base1 and base2: 23 of 23.

**Verdict (provisional):** meets the bar: q = 1.0120, upper limit 1.0225 <= 1.03.

Runs whose end load exceeded 6: 5.
Without them (23 blocks): q = 1.0126 (0.9988 to 1.0266), c = 1.0020 (0.9979 to 1.0061); verdict: meets the bar: q = 1.0126, upper limit 1.0266 <= 1.03.

Per fixture (q with its own 95 percent interval):

| fixture | blocks | q | lower | upper | r | c | old_ms_per_gradient |
| --- | --- | --- | --- | --- | --- | --- | --- |
| gengamma_relaxed | 5 | 1.0078 | 0.9935 | 1.0223 | 1.0124 | 1.0046 | 7.024 |
| lognormal_relaxed | 6 | 0.9996 | 0.9866 | 1.0128 | 1.0056 | 1.0060 | 3.312 |
| mspline_spfa | 6 | 1.0167 | 1.0036 | 1.0301 | 1.0143 | 0.9976 | 1.463 |
| weibull_spfa | 6 | 1.0238 | 1.0105 | 1.0372 | 1.0244 | 1.0006 | 3.511 |

Failed runs:

| fixture | block | position | arm | status |
| --- | --- | --- | --- | --- |
| gengamma_relaxed | 3 | 1 | old | failed (exit 0) |
| gengamma_relaxed | 3 | 4 | old | failed (exit 0) |
| gengamma_relaxed | 3 | 5 | base1 | failed (exit 0) |
| gengamma_relaxed | 3 | 6 | base2 | failed (exit 0) |
| gengamma_relaxed | 3 | 7 | base2 | failed (exit 0) |
| gengamma_relaxed | 3 | 8 | base1 | failed (exit 0) |

Pilot: s = 0.0163 (residual SD of the block log q; SD of all block log q 0.0178, between-fixture SD 0.0081), which implies B = 1.

## Fixed point series

Seconds per `grad_log_prob()` call at the origin of the unconstrained space, old program on old data against new program on new data, replicates alternating in order. Ratio new over old: geometric mean of the per-replicate ratios with a t interval; times are medians in milliseconds.

| fixture | replicates | old_ms | new_ms | ratio | lower | upper |
| --- | --- | --- | --- | --- | --- | --- |
| exponential_aft_relaxed | 30 | 1.464 | 1.493 | 1.0304 | 1.0111 | 1.0502 |
| exponential_aft_spfa | 30 | 1.464 | 1.506 | 1.0143 | 0.9980 | 1.0309 |
| exponential_relaxed | 30 | 1.482 | 1.526 | 1.0064 | 0.9897 | 1.0234 |
| exponential_spfa | 30 | 1.485 | 1.499 | 1.0145 | 1.0018 | 1.0273 |
| gamma_relaxed | 30 | 2.510 | 2.673 | 1.0663 | 1.0427 | 1.0906 |
| gamma_spfa | 30 | 2.475 | 2.627 | 1.0745 | 1.0559 | 1.0934 |
| gengamma_relaxed | 30 | 4.783 | 4.821 | 1.0089 | 0.9856 | 1.0328 |
| gengamma_spfa | 30 | 4.757 | 4.794 | 1.0105 | 0.9901 | 1.0313 |
| gompertz_relaxed | 30 | 3.188 | 3.178 | 0.9983 | 0.9788 | 1.0183 |
| gompertz_spfa | 30 | 3.225 | 3.275 | 1.0112 | 0.9901 | 1.0328 |
| loglogistic_relaxed | 30 | 2.097 | 2.135 | 1.0419 | 1.0030 | 1.0823 |
| loglogistic_spfa | 30 | 2.102 | 2.114 | 1.0127 | 0.9996 | 1.0260 |
| lognormal_relaxed | 30 | 1.663 | 1.680 | 0.9889 | 0.9698 | 1.0083 |
| lognormal_spfa | 30 | 1.655 | 1.680 | 1.0092 | 0.9911 | 1.0276 |
| mspline_relaxed | 30 | 1.351 | 1.376 | 1.0198 | 0.9892 | 1.0513 |
| mspline_spfa | 30 | 1.350 | 1.369 | 1.0079 | 0.9834 | 1.0330 |
| mspline_spfa_none | 30 | 1.352 | 1.347 | 0.9989 | 0.9731 | 1.0252 |
| pexp_relaxed | 30 | 1.326 | 1.336 | 0.9799 | 0.9462 | 1.0149 |
| pexp_spfa | 30 | 1.327 | 1.347 | 1.0317 | 0.9969 | 1.0677 |
| pexp_spfa_interval | 30 | 1.513 | 1.521 | 1.0039 | 0.9772 | 1.0314 |
| weibull_aft_relaxed | 30 | 2.607 | 2.652 | 1.0273 | 0.9978 | 1.0576 |
| weibull_aft_spfa | 30 | 2.576 | 2.660 | 1.0306 | 1.0058 | 1.0561 |
| weibull_relaxed | 30 | 2.546 | 2.609 | 1.0197 | 0.9981 | 1.0419 |
| weibull_spfa | 30 | 2.550 | 2.601 | 1.0208 | 0.9942 | 1.0482 |
| weibull_spfa_entry | 30 | 3.012 | 3.065 | 1.0113 | 0.9890 | 1.0341 |
| weibull_spfa_none | 30 | 2.502 | 2.551 | 1.0232 | 0.9967 | 1.0505 |

All fixtures, geometric mean of the fixture ratios: 1.0176.

## R preparation

`mlumr()` up to the sampler (the capture), base tree against candidate tree in alternating R processes, both loaded with `pkgload::load_all(compile = FALSE)`; medians in milliseconds. Report only (decision Q6): flagged above 50 ms or a ratio of 1.25.

| fixture | replicates | base_ms | candidate_ms | ratio | flag |
| --- | --- | --- | --- | --- | --- |
| exponential_aft_relaxed | 20 | 2.9 | 4.8 | 1.675 | flag |
| exponential_aft_spfa | 20 | 2.8 | 4.7 | 1.692 | flag |
| exponential_relaxed | 20 | 2.9 | 4.8 | 1.656 | flag |
| exponential_spfa | 20 | 3.0 | 4.8 | 1.626 | flag |
| gamma_relaxed | 20 | 2.8 | 5.0 | 1.750 | flag |
| gamma_spfa | 20 | 2.8 | 4.9 | 1.741 | flag |
| gengamma_relaxed | 20 | 2.9 | 9.0 | 3.121 | flag |
| gengamma_spfa | 20 | 2.8 | 5.0 | 1.759 | flag |
| gompertz_relaxed | 20 | 2.8 | 4.8 | 1.687 | flag |
| gompertz_spfa | 20 | 2.8 | 4.7 | 1.688 | flag |
| loglogistic_relaxed | 20 | 2.9 | 4.9 | 1.732 | flag |
| loglogistic_spfa | 20 | 2.8 | 4.9 | 1.776 | flag |
| lognormal_relaxed | 20 | 2.8 | 5.0 | 1.756 | flag |
| lognormal_spfa | 20 | 2.8 | 4.8 | 1.695 | flag |
| mspline_relaxed | 20 | 5.4 | 7.4 | 1.359 | flag |
| mspline_spfa | 20 | 5.3 | 7.6 | 1.420 | flag |
| mspline_spfa_none | 20 | 22.2 | 25.9 | 1.168 |  |
| pexp_relaxed | 20 | 5.3 | 7.1 | 1.351 | flag |
| pexp_spfa | 20 | 5.2 | 7.0 | 1.360 | flag |
| pexp_spfa_interval | 20 | 5.1 | 7.1 | 1.399 | flag |
| weibull_aft_relaxed | 20 | 2.8 | 4.7 | 1.672 | flag |
| weibull_aft_spfa | 20 | 2.8 | 4.7 | 1.686 | flag |
| weibull_relaxed | 20 | 2.9 | 4.8 | 1.678 | flag |
| weibull_spfa | 20 | 2.8 | 4.7 | 1.675 | flag |
| weibull_spfa_entry | 20 | 3.0 | 5.0 | 1.691 | flag |
| weibull_spfa_none | 20 | 7.9 | 4.7 | 0.599 |  |

## Fixture data

Old data from the base tree's R, new data from the candidate's. `old_fields_identical`: every field the old program reads is in the new data and `identical()`. Then the old program on the old data against the new program on the new data at the origin and two N(0, 1) points: log density with and without the Jacobian and gradient (exactly equal counted), and every output under the gate's two-treatment view, within the gate's tolerance.

| fixture | old_program | new_program | old_fields_identical | new_fields_added | lp_grad_exact | lp_grad_compared | outputs_within_tolerance | outputs_compared | old_ms_per_gradient | new_ms_per_gradient |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| exponential_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 1.736 | 1.785 |
| exponential_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 1.651 | 1.686 |
| weibull_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 2.822 | 2.853 |
| weibull_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 2.896 | 2.893 |
| gompertz_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 3.579 | 3.584 |
| gompertz_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 3.489 | 3.634 |
| exponential_aft_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 1.634 | 1.666 |
| exponential_aft_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 1.560 | 1.662 |
| weibull_aft_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 3.199 | 3.035 |
| weibull_aft_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 2.860 | 2.947 |
| lognormal_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 1.881 | 1.871 |
| lognormal_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 1.828 | 1.884 |
| loglogistic_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 2.311 | 2.440 |
| loglogistic_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 2.600 | 3.877 |
| gamma_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 2.798 | 2.986 |
| gamma_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 2.787 | 2.974 |
| gengamma_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 5.339 | 5.327 |
| gengamma_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 5.212 | 5.276 |
| mspline_spfa | mlumr_survival_mspline_spfa | mlumr_survival_mspline | TRUE | 38 | 12 | 12 | 114 | 114 | 1.505 | 1.513 |
| mspline_relaxed | mlumr_survival_mspline_relaxed | mlumr_survival_mspline | TRUE | 38 | 12 | 12 | 120 | 120 | 1.579 | 1.696 |
| pexp_spfa | mlumr_survival_mspline_spfa | mlumr_survival_mspline | TRUE | 38 | 12 | 12 | 114 | 114 | 1.824 | 1.641 |
| pexp_relaxed | mlumr_survival_mspline_relaxed | mlumr_survival_mspline | TRUE | 38 | 12 | 12 | 120 | 120 | 1.692 | 1.712 |
| weibull_spfa_none | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 3.062 | 2.961 |
| mspline_spfa_none | mlumr_survival_mspline_spfa | mlumr_survival_mspline | TRUE | 38 | 12 | 12 | 114 | 114 | 1.503 | 1.487 |
| weibull_spfa_entry | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 3.441 | 3.489 |
| pexp_spfa_interval | mlumr_survival_mspline_spfa | mlumr_survival_mspline | TRUE | 38 | 12 | 12 | 114 | 114 | 1.696 | 1.696 |

## Programs

Compiled before the study with the same CmdStan and no `cpp_options` or `stanc_options` on any side (the CmdStan `make/local` is in `session.txt`). Reported, not judged.

| side | program | compile_seconds | exe_MB | reused | key |
| --- | --- | --- | --- | --- | --- |
| old | mlumr_survival_spfa | 12.3 | 3.16 | TRUE | 3097254056fc0e5251b707d162aa6cc5 |
| old | mlumr_survival_relaxed | 10.7 | 3.17 | TRUE | 248f0a94c1f93069a81f9bb011096f5e |
| old | mlumr_survival_mspline_spfa | 12.5 | 3.24 | TRUE | b7beb73064e46188f344912b3e505b5a |
| old | mlumr_survival_mspline_relaxed | 12.7 | 3.27 | TRUE | 23730508a1ea34807b2ad809b4c1d63c |
| new | mlumr_survival | 16.2 | 3.66 | TRUE | d0eaefae62cf165b2fdc531738be3df1 |
| new | mlumr_survival_mspline | 17.7 | 3.66 | TRUE | 1e5d9665ef32c49807dc47fde3305aeb |
| control | mlumr_survival_spfa | 10.2 | 3.14 | TRUE | 3097254056fc0e5251b707d162aa6cc5 |
| control | mlumr_survival_relaxed | 10.9 | 3.16 | TRUE | 248f0a94c1f93069a81f9bb011096f5e |
| control | mlumr_survival_mspline_spfa | 12.7 | 3.22 | TRUE | b7beb73064e46188f344912b3e505b5a |
| control | mlumr_survival_mspline_relaxed | 12.5 | 3.26 | TRUE | 23730508a1ea34807b2ad809b4c1d63c |

