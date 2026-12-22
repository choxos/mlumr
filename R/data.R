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
#' @format A data frame with 3327 rows and 12 columns:
#' \describe{
#'   \item{study, treatment}{study and treatment labels; the treatments are
#'     etanercept (\code{ETN}), ixekizumab every two or four weeks
#'     (\code{IXE_Q2W}, \code{IXE_Q4W}) and ustekinumab (\code{UST})}
#'   \item{subject}{row identifier}
#'   \item{pasi75, pasi90, pasi100}{binary PASI 75, PASI 90 and PASI 100
#'     response indicators; a PASI 100 responder is also a PASI 90 and a
#'     PASI 75 responder, so the three give one ordered outcome}
#'   \item{age, bsa, weight, durnpso, prevsys, psa}{patient covariates (age in
#'     years, body-surface area in percent, weight in kg, duration of psoriasis
#'     in years, and previous systemic treatment and psoriatic arthritis as 1/0
#'     indicators)}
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
#' @format A data frame with 11 rows, one per arm, and 18 columns:
#' \describe{
#'   \item{study, treatment}{study and treatment labels; the treatments are
#'     etanercept (\code{ETN}), secukinumab 150 mg and 300 mg
#'     (\code{SEC_150}, \code{SEC_300}) and ustekinumab (\code{UST})}
#'   \item{pasi75_r, pasi90_r, pasi100_r}{numbers of PASI 75, PASI 90 and
#'     PASI 100 responders; each count includes the responders at the higher
#'     levels}
#'   \item{pasi75_n, pasi90_n, pasi100_n}{the denominators, equal within a row}
#'   \item{age_mean, age_sd, bsa_mean, bsa_sd, weight_mean, weight_sd,
#'     durnpso_mean, durnpso_sd}{means and standard deviations of age,
#'     body-surface area (percent), weight and duration of psoriasis}
#'   \item{prevsys_prop, psa_prop}{proportions with previous systemic treatment
#'     and with psoriatic arthritis}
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

#' Fluoride toothpaste trials: simulated patients of two studies (count)
#'
#' Simulated children of the fluoride arms of Reed 1973 and Fogels 1988, two
#' trials of fluoride toothpastes, for count analyses of several treatments;
#' pair with \code{\link{caries_studies_agd}}. No row is a real patient: each
#' arm is simulated to reproduce the summaries reported for it.
#'
#' @format A data frame with 3041 rows and 7 columns:
#' \describe{
#'   \item{study, treatment}{study and treatment labels; the treatment is the
#'     fluoride concentration band, named by its usual strength (\code{F250},
#'     \code{F500}, \code{F1000}, \code{F1450}; see
#'     \code{\link{caries_studies_agd}})}
#'   \item{subject}{row identifier}
#'   \item{dmft}{count of new decayed, missing and filled permanent teeth over
#'     the follow-up (the DMFT increment)}
#'   \item{years}{follow-up in years, the exposure of the count}
#'   \item{age}{age at baseline in years}
#'   \item{baseline}{decayed, missing and filled permanent tooth surfaces
#'     (DMFS) at baseline}
#' }
#'
#' @details The arms are Reed 1973 at 250 ppm (379 children), 500 ppm (387) and
#'   1000 ppm (362), followed for 2 years, and Fogels 1988 at 1000 ppm (950) and
#'   1500 ppm (963), followed for 3 years.
#'
#'   \strong{How they are simulated.} In each arm the ages follow a beta
#'   distribution on the reported age range and the baseline surfaces a rounded
#'   gamma distribution, with the arm's mean and SD and a correlation of 0.4. The
#'   counts are negative binomial, with a log rate per year that rises with age
#'   (rate ratio 1.05 per year of age) and with the baseline surfaces (1.04 per
#'   surface) by the same amount in every arm; the intercept and the dispersion
#'   of each arm come from its reported mean and SD of the increment. The counts
#'   are then moved by single units until the arm has the reported number of
#'   children, mean and SD of the increment to rounding. The SD of age in Reed
#'   1973 is not reported and is derived as for
#'   \code{\link{caries_studies_agd}}. The correlation, the two rate ratios and
#'   the negative binomial shape are choices of this example, not findings of the
#'   trials. In this one sample a negative binomial regression with an intercept
#'   per arm estimates rate ratios of 1.04 per year of age and 1.04 per surface.
#'
#'   The trials are randomized, and Reed 1973 has a placebo arm. It is dropped
#'   here only for illustration; see \code{\link{caries_studies_agd}}.
#'
#' @source Simulated with seed 2026 from the summaries of the two trials in
#'   Walsh T, Worthington HV, Glenny AM, Marinho VC, Jeroncic A (2019). Fluoride
#'   toothpastes of different concentrations for preventing dental caries.
#'   \emph{Cochrane Database of Systematic Reviews}, Issue 3, CD007868,
#'   \doi{10.1002/14651858.CD007868.pub3}. See
#'   \code{data-raw/prepare_caries_studies.R}.
"caries_studies_ipd"

#' Fluoride toothpaste trials: aggregate data of 51 studies (count)
#'
#' Arm-level summaries of the increment of decayed, missing and filled permanent
#' teeth (DMFT) in children and adolescents using fluoride toothpastes of
#' different concentrations, for count analyses of several treatments; pair with
#' \code{\link{caries_studies_ipd}}.
#'
#' @format A data frame with 63 rows, one per arm, and 19 columns:
#' \describe{
#'   \item{study}{study label}
#'   \item{treatment, band}{fluoride concentration band, short label and range:
#'     \code{F250} (250 ppm, 2 arms), \code{F500} (440 to 550 ppm, 1),
#'     \code{F1000} (1000 to 1250 ppm, 47), \code{F1450} (1450 to 1500 ppm, 6),
#'     \code{F1700} (1700 to 2200 ppm, 2) and \code{F2400} (2400 to 2800 ppm, 5)}
#'   \item{n}{number of children}
#'   \item{r}{total count of new affected teeth, \code{dmft_mean * n} rounded to
#'     a whole number}
#'   \item{E}{exposure in child-years, \code{n * years}}
#'   \item{years}{time at which the increment was measured, in years}
#'   \item{dmft_mean, dmft_sd}{reported mean and SD of the increment}
#'   \item{dmft_sd_from}{\code{"derived"} where the SD was not reported by the
#'     trial and was derived by the authors of the source}
#'   \item{age_mean, age_sd}{mean and SD of age at baseline}
#'   \item{baseline_mean, baseline_sd}{mean and SD of the decayed, (missing) and
#'     filled permanent surfaces at baseline}
#'   \item{baseline_index}{\code{"DMFS"}, or \code{"DFS"} where only the index
#'     without missing surfaces is reported}
#'   \item{age_mean_from, age_sd_from, baseline_mean_from, baseline_sd_from}{
#'     whether the value is reported or derived; see Details}
#' }
#'
#' @details \strong{An increment as a count.} A trial reports the mean change in
#'   the number of affected teeth per child. The total over an arm is read as a
#'   count, the mean times the number of children, rounded. Many trials report a
#'   net increment, from which apparent reversals are subtracted, so the
#'   increment of a child can be negative, which a count cannot; the arm totals
#'   are all positive, and the reading is an approximation. Di Maggio 1980 is left
#'   out because the SD of its increment (0.21 for a mean of 1.95 in 22 children)
#'   is too small for a count. Some trials count decayed and filled teeth only.
#'   The numbers of Marks 1994 are adjusted means with one common SD.
#'
#'   \strong{Derived covariate summaries.} The \code{_from} columns mark them.
#'   \itemize{
#'     \item A mean age that is not reported is the middle of the reported age
#'       range (\code{"range"}).
#'     \item An SD of age that is not reported is the width of the range times
#'       0.29, the mean ratio of SD to width over the groups that report both;
#'       the children of Slack 1967 and Held 1968b, without a range, are taken to
#'       span one year.
#'     \item An SD of the baseline surfaces is computed from the standard error
#'       where that is reported, and otherwise predicted from the mean by a
#'       regression of log SD on log mean over the groups that report one.
#'     \item Cahen 1982 reports the baseline of its placebo group only, which
#'       stands for its fluoride arm (\code{"placebo group"}).
#'   }
#'   Groups of one study in the same band are pooled into one arm, as in the
#'   source.
#'
#'   \strong{No control arms.} The trials are randomized and most have a placebo
#'   arm. The placebo arms are dropped here only for illustration, so that the
#'   data pose the problem of evidence without a control arm. An analysis of
#'   these trials for a decision would keep them.
#'
#' @source Extracted from the analyses and the characteristics of studies in
#'   Walsh T, Worthington HV, Glenny AM, Marinho VC, Jeroncic A (2019). Fluoride
#'   toothpastes of different concentrations for preventing dental caries.
#'   \emph{Cochrane Database of Systematic Reviews}, Issue 3, CD007868,
#'   \doi{10.1002/14651858.CD007868.pub3}. See
#'   \code{data-raw/prepare_caries_studies.R}, which holds every extracted
#'   number.
"caries_studies_agd"

#' Chronic low back pain trials: simulated patients of two trials (continuous)
#'
#' Simulated patients of the active arms of two randomized trials in chronic
#' non-specific low back pain, Saper 2017 (yoga or a self-care book) and Vibe
#' Fersum 2013 (manual therapy with exercise or cognitive functional therapy), for
#' unanchored analyses of a continuous outcome with several treatments; pair with
#' \code{\link{pain_studies_agd}}. The patients are simulated, not real: only the
#' arm-level summaries come from the trials.
#'
#' @format A data frame with 285 rows and 7 columns:
#' \describe{
#'   \item{study}{study label}
#'   \item{treatment}{\code{Exercise} (Saper 2017, 127 patients),
#'     \code{Education} (Saper 2017, 64), \code{Manual} (Vibe Fersum 2013, 43) or
#'     \code{Psychological} (Vibe Fersum 2013, 51)}
#'   \item{subject}{row number, used as patient identifier}
#'   \item{pain}{pain intensity at follow-up, 0 (none) to 100 (worst): at 12
#'     weeks in Saper 2017 and 3 months in Vibe Fersum 2013}
#'   \item{baseline}{pain intensity at baseline, 0 to 100}
#'   \item{female}{1 for women, 0 for men}
#'   \item{age}{age, years}
#' }
#'
#' @details Each simulated arm has the trial's number of patients and number of
#'   women, and its means and SDs of pain at follow-up, baseline pain and age, up
#'   to rounding. Baseline pain follows a beta distribution on 0 to 100 and age
#'   one on 18 to 65.
#'
#'   What the trials do not report is assumed: a correlation of 0.1 between each
#'   two of baseline pain, sex and age, and, for pain at follow-up, slopes of 0.4
#'   per point of baseline pain, 2 points for women and 0.1 points per year of age,
#'   the same in every arm. The residual is normal and is made uncorrelated with
#'   the three covariates within each arm. Pain is then cut at 0 and 100. More than
#'   a quarter of the \code{Psychological} arm lies at 0, so its slope on baseline
#'   pain in the sample is lower (0.32). Slopes estimated from these data say
#'   nothing about patients with back pain.
#'
#' @source Simulated with seed 2026 from the summaries in
#'   Saper RB, Lemaster C, Delitto A, et al. (2017). Yoga, physical therapy, or
#'   education for chronic low back pain: a randomized noninferiority trial.
#'   \emph{Annals of Internal Medicine}, 167(2), 85-94, \doi{10.7326/M16-2579},
#'   and Vibe Fersum K, O'Sullivan P, Skouen JS, Smith A, Kvale A (2013). Efficacy
#'   of classification-based cognitive functional therapy in patients with
#'   non-specific chronic low back pain: a randomized controlled trial.
#'   \emph{European Journal of Pain}, 17(6), 916-928,
#'   \doi{10.1002/j.1532-2149.2012.00252.x}. See
#'   \code{data-raw/prepare_pain_studies.R}.
"pain_studies_ipd"

#' Chronic low back pain trials: aggregate data of 12 trials (continuous)
#'
#' Arm-level summaries of pain intensity after conservative treatments of chronic
#' non-specific low back pain, for analyses of a continuous outcome with several
#' treatments; pair with \code{\link{pain_studies_ipd}}.
#'
#' @format A data frame with 15 rows, one per arm, and 16 columns:
#' \describe{
#'   \item{study}{study label}
#'   \item{treatment}{class of treatment: \code{Exercise} (4 arms),
#'     \code{Manual} (4), \code{Education} (3), \code{Psychological} (2) or
#'     \code{Multidisciplinary} (2)}
#'   \item{therapy}{what the patients of the arm received}
#'   \item{week}{weeks from baseline to the measurement}
#'   \item{n}{number of patients behind the mean at follow-up}
#'   \item{pain_mean, pain_sd, pain_se}{mean pain intensity at follow-up on a scale
#'     of 0 to 100, its SD and its standard error}
#'   \item{baseline_mean, baseline_sd}{mean and SD of pain intensity at baseline}
#'   \item{female_mean}{proportion of women}
#'   \item{age_mean, age_sd}{mean and SD of age, years}
#'   \item{pain_sd_from, baseline_sd_from}{\code{"reported"}, or
#'     \code{"confidence interval"} where the SD is derived from one}
#'   \item{age_from}{\code{"reported"}, or \code{"median and quartiles"} where the
#'     mean and SD of age are derived from them}
#' }
#'
#' @details \strong{Choice of trials.} The trials were found through a network
#'   meta-analysis (Belavy and others, 2026), and every number was then read in
#'   the report of the trial itself. A trial is included if it has at least 30
#'   patients per arm, measured pain on a numeric or visual analog scale 4 to 13
#'   weeks after baseline, reports the mean at follow-up with an SD or a confidence
#'   interval and the baseline pain, age and sex of its patients, and can be read
#'   without a subscription. The last condition removes many large trials: this is
#'   an example, not a summary of the evidence on these treatments.
#'
#'   \strong{Derived values.} Ratings on a scale of 0 to 10 are multiplied by 10.
#'   Groups of one class within a trial are pooled into one arm (Areeudomwong 2019,
#'   Geisser 2005, Schulz 2019). \code{pain_se} is \code{pain_sd / sqrt(n)}. Where a
#'   trial gives a 95\% confidence interval and no SD, the SD is half the width of
#'   the interval over the t quantile, times \code{sqrt(n)}. For Sorensen 2010, the
#'   mean age is the mean of the median and the two quartiles, and the SD is the
#'   distance between the quartiles over 1.35.
#'
#'   \strong{Points to know.} The covariates describe the patients in the baseline
#'   table of the trial, sometimes a few more than the \code{n} behind the mean.
#'   The visit of Sorensen 2010 took place 2 to 4 months after baseline;
#'   \code{week} is the middle. For Areeudomwong 2019 the visit at the end of the
#'   4-week program is used, because the report does not say from when its later
#'   three-month visit counts. Of Smeets 2006 only the combined treatment is
#'   included, because the mean and SD of the others are not reported; its
#'   \code{n} comes from another table of the report. Toelle 2019 averages current,
#'   worst and average pain; Smeets 2006 measured current pain.
#'
#'   \strong{No control arms.} The trials are randomized. Arms of usual care, sham
#'   treatment, waiting lists and conventional physiotherapy are dropped here only
#'   for illustration, so that the data pose the problem of evidence without a
#'   control arm. An analysis of these trials for a decision would keep them.
#'
#' @source The reports of the trials: Areeudomwong 2019
#'   (\doi{10.21315/mjms2019.26.6.8}), Brodsky 2019
#'   (\doi{10.1177/2164956119846055}), Dougherty 2014
#'   (\doi{10.1177/2151458514544956}), Geisser 2005
#'   (\doi{10.1097/01.ajp.0000135237.89834.23}), Kamioka 2011
#'   (\doi{10.1007/s12199-010-0170-1}), Kogure 2015
#'   (\doi{10.1371/journal.pone.0144325}), Petrozzi 2019
#'   (\doi{10.1186/s12998-019-0277-4}), Rutledge 2018
#'   (\doi{10.1097/AJP.0000000000000555}), Schulz 2019
#'   (\doi{10.1186/s12998-019-0243-1}), Smeets 2006
#'   (\doi{10.1186/1471-2474-7-5}), Sorensen 2010
#'   (\doi{10.1186/1471-2474-11-212}) and Toelle 2019
#'   (\doi{10.1038/s41746-019-0109-x}). They were found through
#'   Belavy DL, Saueressig T, Arora NK, et al. (2026). Conservative treatments for
#'   chronic non-specific low back pain: time course network meta-analysis.
#'   \emph{BMJ Medicine}, 5(1), e001908, \doi{10.1136/bmjmed-2025-001908}. See
#'   \code{data-raw/prepare_pain_studies.R}, which holds every number as typed.
"pain_studies_agd"
