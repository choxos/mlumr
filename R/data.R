# Example datasets bundled with mlumr.
#
# The psoriasis and ndmm datasets are subsets of datasets distributed by the
# multinma package (GPL-3), trimmed to the arms and columns used in mlumr's
# vignettes (one pair of arms, and every study without its control arm) and
# re-exposed so the examples are self-contained (see
# data-raw/prepare_multinma_subsets.R). The shoulder and
# caries datasets (further below) are synthetic. Provenance and original trial
# sources are in each @source. Note: multinma's psoriasis/ndmm individual patient
# data are themselves simulated / reconstructed (not real patient records).

#' Plaque psoriasis: index individual patient data (binary)
#'
#' Individual patient data for the index arm (UNCOVER-2, ixekizumab Q4W), the
#' binary (PASI 75 response) ML-UMR worked example; pair with
#' \code{\link{psoriasis_agd}}.
#'
#' @format A data frame with 347 rows and 8 columns:
#' \describe{
#'   \item{study, treatment}{study and treatment labels}
#'   \item{subject}{row identifier}
#'   \item{pasi75}{binary PASI 75 response indicator}
#'   \item{age, bsa, weight, prevsys}{patient covariates (age in years,
#'     body-surface area in percent, weight in kg, and previous systemic
#'     treatment as a 1/0 indicator)}
#' }
#'
#'   \code{weight} is missing for 2 of the 347 rows, as it is in the multinma
#'   source. \code{\link{set_ipd}} drops incomplete rows with a warning, so a
#'   fit adjusting for weight uses 345 of them.
#' @details The two source trials are not genuinely disconnected: UNCOVER-2 and
#'   FIXTURE both include placebo and etanercept arms. Those arms are omitted
#'   here deliberately, so that this pair of datasets poses the unanchored
#'   problem ML-UMR exists for.
#'
#' @source The UNCOVER-2 ixekizumab-Q4W arm of
#'   \code{multinma::plaque_psoriasis_ipd} (GPL-3; Phillippo, \emph{multinma},
#'   2024, \doi{10.5281/zenodo.3904454}), subset to the columns used in the binary
#'   vignette. multinma provides \emph{simulated} IPD resembling the UNCOVER-2 /
#'   UNCOVER-3 (ixekizumab; Griffiths et al. 2015,
#'   \doi{10.1016/s0140-6736(15)60125-8}) and secukinumab (Langley et al. 2014,
#'   \doi{10.1056/nejmoa1314258}) plaque-psoriasis trials. See
#'   \code{data-raw/prepare_multinma_subsets.R}.
"psoriasis_ipd"

#' Plaque psoriasis: comparator aggregate data (binary)
#'
#' Aggregate (arm-level) summary for the comparator arm (FIXTURE, secukinumab
#' 300 mg), the AgD comparator in the binary ML-UMR example; pair with
#' \code{\link{psoriasis_ipd}}.
#'
#' @format A data frame with 1 row and 11 columns: \code{study},
#'   \code{treatment}; response counts \code{pasi75_r} / \code{pasi75_n}; and
#'   covariate summaries \code{age_mean} / \code{age_sd}, \code{bsa_mean} /
#'   \code{bsa_sd}, \code{weight_mean} / \code{weight_sd}, and
#'   \code{prevsys_prop} (a proportion).
#' @source The FIXTURE secukinumab-300 arm of
#'   \code{multinma::plaque_psoriasis_agd} (GPL-3; Phillippo, \emph{multinma},
#'   2024), subset to the columns used in the binary vignette. See
#'   \code{\link{psoriasis_ipd}} for the original trial sources.
"psoriasis_agd"

#' Newly diagnosed multiple myeloma: index individual patient data (survival)
#'
#' Individual patient data for the index arm (McCarthy 2012, lenalidomide), the
#' survival (progression-free survival) ML-UMR worked example; pair with
#' \code{\link{ndmm_agd}} and \code{\link{ndmm_agd_covs}}.
#'
#' @format A data frame with 231 rows and 9 columns:
#' \describe{
#'   \item{study, treatment}{study and treatment labels}
#'   \item{subject}{row identifier}
#'   \item{age, iss_stage3, response_cr_vgpr, male}{patient covariates}
#'   \item{eventtime, status}{progression-free survival time and event
#'     indicator (1 = event, 0 = censored)}
#' }
#' @details The two source trials are not genuinely disconnected: McCarthy 2012
#'   and Morgan 2012 both include a placebo arm. Those arms are omitted here
#'   deliberately, so that this pair of datasets poses the unanchored problem
#'   ML-UMR exists for.
#'
#'   McCarthy 2012 is the index arm because population overlap, not sample size,
#'   governs how far an unanchored comparison has to extrapolate. Unanchored MAIC
#'   effective sample size against the Morgan 2012 thalidomide arm is 35.8 of 231
#'   (15.5\%) for McCarthy 2012, against 3.0 of 126 (2.4\%) for the Palumbo 2014
#'   lenalidomide arm, the other candidate for this comparison. See
#'   \code{data-raw/prepare_multinma_subsets.R} for the full pair ranking.
#'
#' @source The McCarthy-2012 lenalidomide arm of \code{multinma::ndmm_ipd} (GPL-3;
#'   Phillippo, \emph{multinma}, 2024), subset to the columns used in the survival
#'   vignette. multinma provides \emph{simulated} IPD resembling published
#'   newly-diagnosed-multiple-myeloma trials; the vignette compares lenalidomide
#'   (McCarthy et al. 2012) with thalidomide (Morgan et al. 2012). See
#'   \code{data-raw/prepare_multinma_subsets.R}.
"ndmm_ipd"

#' Newly diagnosed multiple myeloma: comparator pseudo-IPD (survival)
#'
#' Reconstructed Kaplan-Meier pseudo-IPD for the comparator arm (Morgan 2012,
#' thalidomide), the survival AgD comparator; pair with \code{\link{ndmm_ipd}}
#' and \code{\link{ndmm_agd_covs}}.
#'
#' @format A data frame with 408 rows and 5 columns: \code{study},
#'   \code{treatment}, \code{subject}, \code{eventtime}, \code{status}.
#' @source The Morgan-2012 thalidomide arm of \code{multinma::ndmm_agd} (GPL-3;
#'   Phillippo, \emph{multinma}, 2024); event/censoring times reconstructed from
#'   published Kaplan-Meier curves. See \code{\link{ndmm_ipd}} for trial sources.
"ndmm_agd"

#' Newly diagnosed multiple myeloma: comparator covariate summaries (survival)
#'
#' Published covariate summaries for the comparator arm (Morgan 2012,
#' thalidomide), supplying the covariate moments for the AgD integration points.
#'
#' @format A data frame with 1 row and 7 columns: \code{study},
#'   \code{treatment}, \code{age_mean} / \code{age_sd}, and the proportions
#'   \code{iss_stage3_prop}, \code{response_cr_vgpr_prop}, \code{male_prop}.
#' @source The Morgan-2012 thalidomide row of \code{multinma::ndmm_agd_covs}
#'   (GPL-3; Phillippo, \emph{multinma}, 2024), subset to the columns used in the
#'   survival vignette. See \code{\link{ndmm_ipd}} for trial sources.
"ndmm_agd_covs"

#' Plaque psoriasis: patients of four studies (binary, ordered)
#'
#' Individual patient data of every active arm of IXORA-S, UNCOVER-1, UNCOVER-2
#' and UNCOVER-3, for analyses of several treatments; pair with
#' \code{\link{psoriasis_studies_agd}}.
#'
#' @format A data frame with 3327 rows and 10 columns:
#' \describe{
#'   \item{study, treatment}{study and treatment labels; the treatments are
#'     etanercept (\code{ETN}), ixekizumab every two or four weeks
#'     (\code{IXE_Q2W}, \code{IXE_Q4W}) and ustekinumab (\code{UST})}
#'   \item{subject}{row identifier}
#'   \item{pasi75, pasi90, pasi100}{binary PASI 75, PASI 90 and PASI 100
#'     response indicators; a PASI 100 responder is also a PASI 90 and a
#'     PASI 75 responder, so the three give one ordered outcome}
#'   \item{age, bsa, weight, prevsys}{patient covariates (age in years,
#'     body-surface area in percent, weight in kg, and previous systemic
#'     treatment as a 1/0 indicator)}
#' }
#'
#' @details The arms are:
#'   \tabular{lrrrr}{
#'     study \tab ETN \tab IXE_Q2W \tab IXE_Q4W \tab UST \cr
#'     IXORA-S \tab \tab 118 \tab \tab 142 \cr
#'     UNCOVER-1 \tab \tab 433 \tab 432 \tab \cr
#'     UNCOVER-2 \tab 357 \tab 350 \tab 347 \tab \cr
#'     UNCOVER-3 \tab 382 \tab 384 \tab 382 \tab
#'   }
#'
#'   The source trials are randomized, and all but IXORA-S and CLEAR have a
#'   placebo arm. The placebo arms are dropped here only for illustration, so
#'   that the data pose the problem of evidence without a control arm. An
#'   analysis of these trials for a decision would keep them.
#'
#'   \code{weight} is missing for 4 rows, as it is in the multinma source.
#'   \code{\link{set_ipd}} drops incomplete rows with a warning.
#'
#' @source The arms other than placebo of \code{multinma::plaque_psoriasis_ipd}
#'   (GPL-3; Phillippo, \emph{multinma}, 2024, \doi{10.5281/zenodo.3904454}),
#'   subset to the columns above. multinma provides \emph{simulated} patients
#'   resembling those of the trials. See
#'   \code{data-raw/prepare_multinma_subsets.R}.
"psoriasis_studies_ipd"

#' Plaque psoriasis: aggregate data of five studies (binary, ordered)
#'
#' Arm-level summaries of every active arm of CLEAR, ERASURE, FEATURE, FIXTURE
#' and JUNCTURE, for analyses of several treatments; pair with
#' \code{\link{psoriasis_studies_ipd}}.
#'
#' @format A data frame with 11 rows, one per arm, and 15 columns:
#' \describe{
#'   \item{study, treatment}{study and treatment labels; the treatments are
#'     etanercept (\code{ETN}), secukinumab 150 mg and 300 mg
#'     (\code{SEC_150}, \code{SEC_300}) and ustekinumab (\code{UST})}
#'   \item{pasi75_r, pasi90_r, pasi100_r}{numbers of PASI 75, PASI 90 and
#'     PASI 100 responders; each count includes the responders at the higher
#'     levels}
#'   \item{pasi75_n, pasi90_n, pasi100_n}{the denominators, equal within a row}
#'   \item{age_mean, age_sd, bsa_mean, bsa_sd, weight_mean, weight_sd}{means and
#'     standard deviations of age, body-surface area (percent) and weight}
#'   \item{prevsys_prop}{proportion with previous systemic treatment}
#' }
#' @details The placebo arms of the randomized source trials are dropped only
#'   for illustration; see \code{\link{psoriasis_studies_ipd}}.
#' @source The arms other than placebo of \code{multinma::plaque_psoriasis_agd}
#'   (GPL-3; Phillippo, \emph{multinma}, 2024, \doi{10.5281/zenodo.3904454}),
#'   subset to the columns above. See
#'   \code{data-raw/prepare_multinma_subsets.R}.
"psoriasis_studies_agd"

#' Newly diagnosed multiple myeloma: patients of three studies (survival)
#'
#' Individual patient data of the lenalidomide arms of Attal 2012, McCarthy 2012
#' and Palumbo 2014, for analyses of several studies; pair with
#' \code{\link{ndmm_studies_agd}} and \code{\link{ndmm_studies_agd_covs}}.
#'
#' @format A data frame with 664 rows (Attal2012 307, McCarthy2012 231,
#'   Palumbo2014 126) and 9 columns:
#' \describe{
#'   \item{study, treatment}{study and treatment labels}
#'   \item{subject}{row identifier}
#'   \item{age, iss_stage3, response_cr_vgpr, male}{patient covariates}
#'   \item{eventtime, status}{progression-free survival time and event
#'     indicator (1 = event, 0 = censored)}
#' }
#' @details The source trials are randomized and each has a placebo arm. The
#'   placebo arms are dropped here only for illustration, so that the data pose
#'   the problem of evidence without a control arm. An analysis of these trials
#'   for a decision would keep them.
#' @source The lenalidomide arms of \code{multinma::ndmm_ipd} (GPL-3; Phillippo,
#'   \emph{multinma}, 2024, \doi{10.5281/zenodo.3904454}), subset to the columns
#'   above. multinma provides \emph{simulated} patients, constructed to resemble
#'   the data of Leahy and Walsh (2019, \doi{10.1002/jrsm.1372}). See
#'   \code{data-raw/prepare_multinma_subsets.R}.
"ndmm_studies_ipd"

#' Newly diagnosed multiple myeloma: pseudo-IPD of two studies (survival)
#'
#' Reconstructed Kaplan-Meier pseudo-IPD of the active arms of Jackson 2019
#' (lenalidomide) and Morgan 2012 (thalidomide); pair with
#' \code{\link{ndmm_studies_ipd}} and \code{\link{ndmm_studies_agd_covs}}.
#'
#' @format A data frame with 1545 rows (Jackson2019 1137, Morgan2012 408) and 5
#'   columns: \code{study}, \code{treatment}, \code{subject}, \code{eventtime},
#'   \code{status}.
#' @details The placebo arms of the randomized source trials are dropped only
#'   for illustration; see \code{\link{ndmm_studies_ipd}}.
#' @source The arms other than placebo of \code{multinma::ndmm_agd} (GPL-3;
#'   Phillippo, \emph{multinma}, 2024, \doi{10.5281/zenodo.3904454}); event and
#'   censoring times reconstructed from published Kaplan-Meier curves. See
#'   \code{data-raw/prepare_multinma_subsets.R}.
"ndmm_studies_agd"

#' Newly diagnosed multiple myeloma: covariate summaries of two studies
#'
#' Published covariate summaries of the active arms of Jackson 2019
#' (lenalidomide) and Morgan 2012 (thalidomide), one row per arm of
#' \code{\link{ndmm_studies_agd}}.
#'
#' @format A data frame with 2 rows and 7 columns: \code{study},
#'   \code{treatment}, \code{age_mean} / \code{age_sd}, and the proportions
#'   \code{iss_stage3_prop}, \code{response_cr_vgpr_prop}, \code{male_prop}.
#' @source The rows other than placebo of \code{multinma::ndmm_agd_covs} (GPL-3;
#'   Phillippo, \emph{multinma}, 2024, \doi{10.5281/zenodo.3904454}), subset to
#'   the columns above. See \code{data-raw/prepare_multinma_subsets.R}.
"ndmm_studies_agd_covs"


# ---------------------------------------------------------------------------
# Simulated example datasets (mlumr's own work, package GPL-3). These are not
# real patient records: each is generated by a model fitted to a real, openly
# licensed (CC BY 4.0) trial, preserving the covariate distributions and the
# covariate-outcome / treatment relationships (the same approach multinma uses
# for its data). The source trials are cited as the modeling basis only; the
# generation is in data-raw/simulate_external_data.R (seed 2026).
# ---------------------------------------------------------------------------

#' Shoulder pain: simulated index IPD (continuous)
#'
#' Simulated individual patient data for the index treatment (arthroscopic
#' subacromial decompression, ASD) in a continuous-outcome ML-UMR example. Pair
#' with \code{\link{shoulder_agd}} (the comparator). Not real patient data.
#'
#' @format A data frame with 147 rows and 7 columns:
#' \describe{
#'   \item{study}{study label (\code{"FIMPACT"})}
#'   \item{treatment}{index treatment label (\code{"ASD"})}
#'   \item{subject}{row identifier}
#'   \item{age}{age in years}
#'   \item{sex}{1 = male, 0 = female}
#'   \item{baseline_vas}{baseline shoulder pain on activity (VAS 0-100)}
#'   \item{pain_vas_activity}{shoulder pain on activity at 24 months (VAS 0-100)}
#' }
#'
#' @details The index and comparator arms come from the same trial, so both
#'   carry the study label \code{"FIMPACT"}. Splitting one randomized trial into a
#'   single-arm IPD source and a single-arm aggregate source is what makes this
#'   an unanchored example that still has a full-data comparison to be checked
#'   against: fitting the two arms together on the complete synthetic records
#'   gives the quantity the unanchored methods are trying to recover once one
#'   arm has been reduced to summaries. That is a data-reduction benchmark. It
#'   is not a randomized reference and not a known population causal effect.
#'   The generator draws treatment first and then synthesizes the covariates
#'   conditional on it, so the synthetic arms are not a fresh randomized
#'   assignment independent of the generated baseline variables; and the
#'   full-data estimate carries its own sampling error. Validating an estimator
#'   against a causal target would need a specified covariate distribution,
#'   potential-outcome mechanism, assignment rule and estimand, which these
#'   records do not provide.
#'   Because the label
#'   is shared, \code{\link{combine_data}} warns that IPD and AgD come from
#'   the same study; that warning is expected here and is the honest reading of
#'   the data. It does not fire for \code{\link{psoriasis_ipd}} or
#'   \code{\link{ndmm_ipd}}, whose arms really do come from different trials.
#' @source Simulated (not real patient data), generated with the \pkg{synthpop}
#'   package (sequential CART; Nowok, Raab and Dibben 2016,
#'   \doi{10.18637/jss.v074.i11}) from the FIMPACT 10-year trial
#'   (BMJ 2025;391:e086201; dataset CC BY 4.0, University of Helsinki / Finnish
#'   Ministry of Education open-data portal,
#'   \doi{10.23729/fd-d323a34b-f698-3bc6-b38d-9c93aeadbe74}), preserving its
#'   covariate and covariate-outcome relationships; fidelity validated with the
#'   \pkg{syntheticdata} package. See \code{data-raw/simulate_external_data.R}.
"shoulder_ipd"

#' Shoulder pain: simulated comparator aggregate data (continuous)
#'
#' Aggregate summary of the comparator treatment (exercise therapy, ET) for the
#' continuous ML-UMR example; pair with \code{\link{shoulder_ipd}}. The two arms
#' are treated as separate single-arm sources to illustrate an unanchored
#' comparison. Not real patient data.
#'
#' @format A data frame with 1 row and 10 columns: \code{study},
#'   \code{treatment}, \code{n}, outcome summary (\code{y_mean}, \code{y_se}) and
#'   covariate summaries (\code{age_mean}/\code{age_sd}, \code{sex_prop} (a
#'   proportion), \code{baseline_vas_mean}/\code{baseline_vas_sd}).
#' @source Simulated; see \code{\link{shoulder_ipd}} for the modeling basis.
"shoulder_agd"

#' Dental caries: simulated index IPD (count)
#'
#' Simulated individual patient data for the index treatment (silver diamine
#' fluoride, SDF) in a count-outcome ML-UMR example; pair with
#' \code{\link{caries_agd}}. Not real patient data.
#'
#' @format A data frame with 103 rows and 8 columns:
#' \describe{
#'   \item{study}{study label (\code{"Ammar 2025"})}
#'   \item{treatment}{index treatment label (\code{"SDF"})}
#'   \item{subject}{row identifier}
#'   \item{age}{age in years}
#'   \item{gender}{1/0 indicator, as coded in the source trial, which does not
#'     record which level is which. Only the covariate's distribution matters
#'     for the adjustment, so the labeling does not affect the estimand.}
#'   \item{log_cfu}{log baseline salivary \emph{S. mutans} count,
#'     \code{log(CFU/mL + 1)}}
#'   \item{dmft}{decayed-missing-filled-teeth count (the count outcome)}
#'   \item{exposure}{Poisson offset, 1 per child. \code{dmft} is a whole-mouth
#'     count with no time at risk and no per-tooth denominator, so the rate is
#'     "dmft per child" and the offset is 1. The column is present because
#'     \code{\link{set_ipd}} requires \code{exposure} for the Poisson family;
#'     \code{log(1) = 0}, so it contributes nothing to the linear predictor.
#'     The comparator's \code{E} is the matching total, one unit per child.}
#' }
#'
#'   \code{log_cfu} is bimodal: 9 of the 103 children (8.7\%) have no
#'   detectable baseline count and so sit at exactly 0, and the rest are
#'   concentrated near 10.9 (SD 0.8). The comparator arm declares this covariate
#'   as a single normal distribution (\code{log_cfu_mean} 11.0,
#'   \code{log_cfu_sd} 0.7) because the source trial's comparator arm contains
#'   no such zeros. Integrating a normal over the comparator therefore puts
#'   almost no weight where the index arm's zero mode sits, so effects adjusted
#'   for \code{log_cfu} extrapolate over that part of the covariate space. This
#'   is a property of the source trial, not of the synthesis; treat it as a
#'   worked illustration of a covariate whose arms are not fully overlapping.
#'
#' @details The index and comparator arms come from the same trial, so both
#'   carry the study label \code{"Ammar 2025"}. Splitting one randomized trial into a
#'   single-arm IPD source and a single-arm aggregate source is what makes this
#'   an unanchored example that still has a full-data comparison to be checked
#'   against: fitting the two arms together on the complete synthetic records
#'   gives the quantity the unanchored methods are trying to recover once one
#'   arm has been reduced to summaries. That is a data-reduction benchmark. It
#'   is not a randomized reference and not a known population causal effect.
#'   The generator draws treatment first and then synthesizes the covariates
#'   conditional on it, so the synthetic arms are not a fresh randomized
#'   assignment independent of the generated baseline variables; and the
#'   full-data estimate carries its own sampling error. Validating an estimator
#'   against a causal target would need a specified covariate distribution,
#'   potential-outcome mechanism, assignment rule and estimand, which these
#'   records do not provide. Here the treatment contrast itself was imposed:
#'   \code{dmft} was a balanced baseline characteristic in the source trial and
#'   the index arm's synthetic counts were thinned binomially to create an
#'   effect, so the benchmark recovers a contrast this package manufactured,
#'   not one the trial reported.
#'   Because the label
#'   is shared, \code{\link{combine_data}} warns that IPD and AgD come from
#'   the same study; that warning is expected here and is the honest reading of
#'   the data. It does not fire for \code{\link{psoriasis_ipd}} or
#'   \code{\link{ndmm_ipd}}, whose arms really do come from different trials.
#' @source Simulated (not real patient data), generated with the \pkg{synthpop}
#'   package (sequential CART; Nowok, Raab and Dibben 2016,
#'   \doi{10.18637/jss.v074.i11}) from the silver-diamine-fluoride vs
#'   nano-silver-fluoride dental caries RCT (Ammar et al., \emph{BMC Oral Health}
#'   2025;25:945, CC BY 4.0; data Synapse syn43185346), preserving the covariate
#'   relationships; fidelity validated with the \pkg{syntheticdata} package. A
#'   plausible caries-arresting SDF effect was imposed for illustration (dmft was
#'   a balanced baseline characteristic in the source trial). See
#'   \code{data-raw/simulate_external_data.R}.
"caries_ipd"

#' Dental caries: simulated comparator aggregate data (count)
#'
#' Aggregate summary of the comparator treatment (nano-silver fluoride, NSF) for
#' the count ML-UMR example; pair with \code{\link{caries_ipd}}. Not real patient
#' data.
#'
#' @format A data frame with 1 row and 10 columns: \code{study},
#'   \code{treatment}, \code{n}, count outcome \code{r} (total dmft) with exposure
#'   \code{E} (n children), and covariate summaries (\code{age_mean}/\code{age_sd},
#'   \code{gender_prop} (a proportion), \code{log_cfu_mean}/\code{log_cfu_sd}).
#' @source Simulated; see \code{\link{caries_ipd}} for the modeling basis.
"caries_agd"
