# Survival consolidation: timing results

Written by `judge.R` on 2026-12-12 21:23 from `results/`.

## Fixed point series

Seconds per `grad_log_prob()` call at the origin of the unconstrained space, old program on old data against new program on new data, replicates alternating in order. Ratio new over old: geometric mean of the per-replicate ratios with a t interval; times are medians in milliseconds.

| fixture | replicates | old_ms | new_ms | ratio | lower | upper |
| --- | --- | --- | --- | --- | --- | --- |
| exponential_aft_relaxed | 30 | 1.504 | 1.525 | 1.0011 | 0.9740 | 1.0289 |
| exponential_aft_spfa | 30 | 1.516 | 1.561 | 1.0440 | 1.0100 | 1.0791 |
| exponential_relaxed | 30 | 1.462 | 1.508 | 1.0420 | 1.0177 | 1.0668 |
| exponential_spfa | 30 | 1.490 | 1.497 | 1.0255 | 1.0036 | 1.0479 |
| gamma_relaxed | 30 | 2.464 | 2.506 | 0.9915 | 0.9664 | 1.0172 |
| gamma_spfa | 30 | 2.491 | 2.531 | 1.0343 | 1.0076 | 1.0617 |
| gengamma_relaxed | 30 | 4.810 | 4.880 | 1.0042 | 0.9797 | 1.0293 |
| gengamma_spfa | 30 | 4.707 | 4.769 | 1.0130 | 0.9859 | 1.0409 |
| gompertz_relaxed | 30 | 3.188 | 3.257 | 1.0153 | 0.9869 | 1.0445 |
| gompertz_spfa | 30 | 3.187 | 3.272 | 1.0142 | 0.9900 | 1.0390 |
| loglogistic_relaxed | 30 | 2.137 | 2.175 | 1.0075 | 0.9822 | 1.0334 |
| loglogistic_spfa | 30 | 2.117 | 2.163 | 1.0373 | 1.0146 | 1.0605 |
| lognormal_relaxed | 30 | 1.666 | 1.692 | 1.0167 | 0.9877 | 1.0467 |
| lognormal_spfa | 30 | 1.667 | 1.685 | 1.0134 | 0.9871 | 1.0405 |
| mspline_relaxed | 30 | 1.544 | 1.494 | 0.9958 | 0.9432 | 1.0513 |
| mspline_spfa | 30 | 1.804 | 1.617 | 0.9521 | 0.8373 | 1.0825 |
| mspline_spfa_none | 30 | 1.419 | 1.425 | 0.9921 | 0.9684 | 1.0164 |
| pexp_relaxed | 30 | 1.679 | 1.686 | 1.1148 | 0.9943 | 1.2497 |
| pexp_spfa | 30 | 1.427 | 1.460 | 1.0298 | 0.9798 | 1.0823 |
| pexp_spfa_interval | 30 | 1.612 | 1.622 | 1.0117 | 0.9841 | 1.0401 |
| weibull_aft_relaxed | 30 | 2.586 | 2.669 | 1.0362 | 1.0106 | 1.0625 |
| weibull_aft_spfa | 30 | 2.668 | 2.711 | 1.0165 | 0.9903 | 1.0434 |
| weibull_relaxed | 30 | 2.492 | 2.619 | 1.0514 | 1.0283 | 1.0750 |
| weibull_spfa | 30 | 2.490 | 2.579 | 1.0486 | 1.0250 | 1.0728 |
| weibull_spfa_entry | 30 | 3.336 | 3.369 | 1.0102 | 0.9776 | 1.0438 |
| weibull_spfa_none | 30 | 2.821 | 2.923 | 1.0029 | 0.9495 | 1.0593 |

All fixtures, geometric mean of the fixture ratios: 1.0197.

## Fixture data

Old data from the base tree's R, new data from the candidate's. `old_fields_identical`: every field the old program reads is in the new data and `identical()`. Then the old program on the old data against the new program on the new data at the origin and two N(0, 1) points: log density with and without the Jacobian and gradient (exactly equal counted), and every output under the gate's two-treatment view, within the gate's tolerance.

| fixture | old_program | new_program | old_fields_identical | new_fields_added | lp_grad_exact | lp_grad_compared | outputs_within_tolerance | outputs_compared | old_ms_per_gradient | new_ms_per_gradient |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| exponential_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 1.400 | 1.429 |
| exponential_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 1.415 | 1.457 |
| weibull_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 2.437 | 2.546 |
| weibull_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 2.313 | 2.364 |
| gompertz_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 2.955 | 2.990 |
| gompertz_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 2.894 | 2.961 |
| exponential_aft_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 1.334 | 1.395 |
| exponential_aft_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 1.347 | 1.380 |
| weibull_aft_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 2.537 | 2.579 |
| weibull_aft_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 2.470 | 2.536 |
| lognormal_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 1.612 | 1.631 |
| lognormal_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 1.551 | 1.641 |
| loglogistic_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 2.022 | 2.139 |
| loglogistic_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 2.022 | 2.032 |
| gamma_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 2.446 | 2.510 |
| gamma_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 2.743 | 2.720 |
| gengamma_spfa | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 4.608 | 4.653 |
| gengamma_relaxed | mlumr_survival_relaxed | mlumr_survival | TRUE | 35 | 12 | 12 | 117 | 117 | 4.703 | 4.841 |
| mspline_spfa | mlumr_survival_mspline_spfa | mlumr_survival_mspline | TRUE | 38 | 12 | 12 | 114 | 114 | 1.212 | 1.216 |
| mspline_relaxed | mlumr_survival_mspline_relaxed | mlumr_survival_mspline | TRUE | 38 | 12 | 12 | 120 | 120 | 1.219 | 1.220 |
| pexp_spfa | mlumr_survival_mspline_spfa | mlumr_survival_mspline | TRUE | 38 | 12 | 12 | 114 | 114 | 1.210 | 1.211 |
| pexp_relaxed | mlumr_survival_mspline_relaxed | mlumr_survival_mspline | TRUE | 38 | 12 | 12 | 120 | 120 | 1.210 | 1.226 |
| weibull_spfa_none | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 2.380 | 2.486 |
| mspline_spfa_none | mlumr_survival_mspline_spfa | mlumr_survival_mspline | TRUE | 38 | 12 | 12 | 114 | 114 | 1.315 | 1.321 |
| weibull_spfa_entry | mlumr_survival_spfa | mlumr_survival | TRUE | 35 | 12 | 12 | 111 | 111 | 3.246 | 3.352 |
| pexp_spfa_interval | mlumr_survival_mspline_spfa | mlumr_survival_mspline | TRUE | 38 | 12 | 12 | 114 | 114 | 1.550 | 1.553 |

## Programs

Compiled before the study with the same CmdStan and no `cpp_options` or `stanc_options` on any side (the CmdStan `make/local` is in `session.txt`). Reported, not judged.

| side | program | compile_seconds | exe_MB | reused | key |
| --- | --- | --- | --- | --- | --- |
| old | mlumr_survival_spfa |  | 3.16 | TRUE | 3097254056fc0e5251b707d162aa6cc5 |
| old | mlumr_survival_relaxed |  | 3.17 | TRUE | 248f0a94c1f93069a81f9bb011096f5e |
| old | mlumr_survival_mspline_spfa |  | 3.24 | TRUE | b7beb73064e46188f344912b3e505b5a |
| old | mlumr_survival_mspline_relaxed |  | 3.27 | TRUE | 23730508a1ea34807b2ad809b4c1d63c |
| new-frozen-include | mlumr_survival | 14.9 | 3.59 | FALSE | 4c128771c1039929ac093332eefbe642 |
| new-frozen-include | mlumr_survival_mspline | 14.8 | 3.66 | FALSE | 62c627e6af0685a5883b55d5b91f94a6 |
| control | mlumr_survival_spfa |  | 3.14 | TRUE | 3097254056fc0e5251b707d162aa6cc5 |
| control | mlumr_survival_relaxed |  | 3.16 | TRUE | 248f0a94c1f93069a81f9bb011096f5e |
| control | mlumr_survival_mspline_spfa |  | 3.22 | TRUE | b7beb73064e46188f344912b3e505b5a |
| control | mlumr_survival_mspline_relaxed |  | 3.26 | TRUE | 23730508a1ea34807b2ad809b4c1d63c |

