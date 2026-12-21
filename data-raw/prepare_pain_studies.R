# Example data of several trials in chronic low back pain (continuous outcome).
#
# Every number below was read in the report of the trial itself. The trials were
# found through a network meta-analysis:
#   Belavy DL, Saueressig T, Arora NK, et al. Conservative treatments for chronic
#   non-specific low back pain: time course network meta-analysis. BMJ Medicine
#   2026;5(1):e001908. doi:10.1136/bmjmed-2025-001908
# No table, file or text of it is reproduced here.
#
# A trial is kept if it is of chronic non-specific low back pain, has at least 30
# patients in the arm, measured pain intensity 4 to 13 weeks after baseline on a
# numeric or visual analog scale, reports baseline pain, age and sex, reports the
# mean of pain at follow-up with an SD or a confidence interval, and could be
# read in full without a subscription. Arms of usual care, sham, waiting lists
# and conventional physiotherapy are dropped, for illustration only.
#
# The trials:
#   Areeudomwong 2019  doi:10.21315/mjms2019.26.6.8
#   Brodsky 2019       doi:10.1177/2164956119846055
#   Dougherty 2014     doi:10.1177/2151458514544956
#   Geisser 2005       doi:10.1097/01.ajp.0000135237.89834.23
#   Kamioka 2011       doi:10.1007/s12199-010-0170-1
#   Kogure 2015        doi:10.1371/journal.pone.0144325
#   Petrozzi 2019      doi:10.1186/s12998-019-0277-4
#   Rutledge 2018      doi:10.1097/AJP.0000000000000555
#   Saper 2017         doi:10.7326/M16-2579
#   Schulz 2019        doi:10.1186/s12998-019-0243-1
#   Smeets 2006        doi:10.1186/1471-2474-7-5
#   Sorensen 2010      doi:10.1186/1471-2474-11-212
#   Toelle 2019        doi:10.1038/s41746-019-0109-x
#   Vibe Fersum 2013   doi:10.1002/j.1532-2149.2012.00252.x
#
# Run from the package root:  Rscript data-raw/prepare_pain_studies.R

# One row per trial group. Pain is on a 0 to 100 scale; ratings of 0 to 10 are
# multiplied by 10. n is the number of patients behind the follow-up mean;
# baseline pain, age and women are of the group's baseline table. lo and hi are
# the limits of a 95% confidence interval, given where the trial has no SD.
#   * Sorensen 2010: the visit was 2 to 4 months after baseline (week 13 is the
#     middle); age is a median with quartiles (age_lo, age_hi).
#   * Smeets 2006: only the combined treatment has a mean and an SD at follow-up;
#     its n is that of the trial's table of visits (the pain table gives none).
#   * Areeudomwong 2019: the visit at the end of the 4-week program is used; the
#     report does not say from when its later "three-month follow-up" counts.
#     Its tables of baseline and follow-up label the two groups the other way
#     round; they are pooled, so the arm does not depend on it.
#   * Petrozzi 2019: 29 women are 53.7% of 54, as printed; the count of men
#     printed beside them does not fit.
groups <- read.csv(text = "
study,treatment,therapy,week,n,pain,sd,lo,hi,base,base_sd,base_lo,base_hi,base_n,women,age,age_sd,age_lo,age_hi
Areeudomwong 2019,Exercise,core stabilization,4,15,17.3,9.6,,,41.3,9.2,,,15,0.800,24.00,8.47,,
Areeudomwong 2019,Exercise,neuromuscular facilitation,4,15,20.7,8.8,,,44.0,14.0,,,15,0.733,24.08,1.00,,
Brodsky 2019,Exercise,group stretching,12,30,29.0,23.9,,,43.3,19.2,,,30,0.700,49.87,8.74,,
Brodsky 2019,Education,self-care book,12,30,30.3,18.7,,,44.0,25.9,,,30,0.567,48.03,10.10,,
Dougherty 2014,Manual,spinal manipulation,12,69,39.27,,33.74,44.81,61.45,,57.56,65.33,69,0.014,76.99,6.77,,
Geisser 2005,Manual,manual therapy and specific exercise,6,21,24.0,20,,,44.5,23,,,21,0.67,39.3,12.8,,
Geisser 2005,Manual,manual therapy and nonspecific exercise,6,15,33.9,25,,,39.1,25,,,15,0.80,36.5,14.4,,
Kamioka 2011,Education,lecture and stretching,12,38,50,19,,,45,20,,,38,1,38.1,13.5,,
Kogure 2015,Manual,arthrokinematic approach,13,90,36.8,17.8,,,54.5,18.2,,,90,0.600,60.0,12.7,,
Petrozzi 2019,Psychological,online program and physical treatment,8,52,28,20,,,51,18,,,54,0.537,50.1,12.8,,
Rutledge 2018,Psychological,cognitive behavioral therapy by telephone,8,33,41,18,,,50,18,,,33,0.375,54.0,14.8,,
Saper 2017,Exercise,yoga,12,127,53,21,,,71,15,,,127,0.567,46.4,10.4,,
Saper 2017,Education,self-care book,12,64,56,22,,,70,14,,,64,0.656,44.2,10.8,,
Schulz 2019,Manual,spinal manipulation and home exercise,12,80,28.5,,24.3,32.8,50.7,16.0,,,81,0.568,72.5,5.6,,
Schulz 2019,Exercise,supervised and home exercise,12,79,32.5,,28.2,36.8,53.1,14.5,,,80,0.475,73.6,5.3,,
Schulz 2019,Exercise,home exercise,12,76,36.4,,32.0,40.7,51.4,14.3,,,80,0.500,74.7,5.6,,
Smeets 2006,Multidisciplinary,physical and cognitive behavioral treatment,10,56,42.31,25.56,,,45.98,23.95,,,61,0.377,40.67,10.14,,
Sorensen 2010,Education,educational program,13,94,46,21,,,61,14,,,103,0.50,40,,33,48
Sorensen 2010,Exercise,individual physical training,13,91,49,22,,,63,15,,,99,0.55,38,,32,47
Toelle 2019,Multidisciplinary,app-based program,12,42,27.0,15.1,,,51.0,10.7,,,42,0.729,41,10.6,,
Vibe Fersum 2013,Manual,manual therapy and exercise,13,43,38,19,,,53,19,,,43,0.488,42.9,12.5,,
Vibe Fersum 2013,Psychological,cognitive functional therapy,13,51,17,17,,,49,20,,,51,0.529,41.0,10.3,,
", strip.white = TRUE)

# ---- what a trial does not report ---------------------------------------------
# An SD from a 95% interval: half its width over the t quantile, times sqrt(n).
# The mean and SD of age from a median and quartiles: (lo + median + hi) / 3 and
# (hi - lo) / 1.35.
sd_of_interval <- function(lo, hi, n) (hi - lo) / 2 / qt(0.975, n - 1) * sqrt(n)
given <- function(x) ifelse(is.na(x), "confidence interval", "reported")
groups$pain_sd_from <- given(groups$sd)
groups$baseline_sd_from <- given(groups$base_sd)
groups$age_from <- ifelse(is.na(groups$age_sd), "median and quartiles", "reported")
groups <- within(groups, {
  sd <- ifelse(is.na(sd), sd_of_interval(lo, hi, n), sd)
  base_sd <- ifelse(is.na(base_sd), sd_of_interval(base_lo, base_hi, base_n), base_sd)
  age <- ifelse(is.na(age_sd), (age_lo + age + age_hi) / 3, age)
  age_sd <- ifelse(is.na(age_sd), (age_hi - age_lo) / 1.35, age_sd)
})
stopifnot(!anyNA(groups[c("sd", "base_sd", "age", "age_sd", "women")]))

# ---- one row per arm: pool the groups of one treatment within a trial ----------
pool_mean <- function(n, m) sum(n * m) / sum(n)
pool_sd <- function(n, m, s) {
  sqrt((sum((n - 1) * s^2) + sum(n * (m - pool_mean(n, m))^2)) / (sum(n) - 1))
}
arm <- paste(groups$study, groups$treatment)
all_arms <- do.call(rbind, lapply(split(groups, factor(arm, unique(arm))), function(g) {
  pain_sd <- pool_sd(g$n, g$pain, g$sd)
  data.frame(
    study = g$study[1], treatment = g$treatment[1],
    therapy = paste(g$therapy, collapse = "; "), week = g$week[1], n = sum(g$n),
    pain_mean = round(pool_mean(g$n, g$pain), 2), pain_sd = round(pain_sd, 2),
    pain_se = round(pain_sd / sqrt(sum(g$n)), 3),
    baseline_mean = round(pool_mean(g$base_n, g$base), 2),
    baseline_sd = round(pool_sd(g$base_n, g$base, g$base_sd), 2),
    female_mean = round(pool_mean(g$base_n, g$women), 3),
    age_mean = round(pool_mean(g$base_n, g$age), 2),
    age_sd = round(pool_sd(g$base_n, g$age, g$age_sd), 2),
    pain_sd_from = g$pain_sd_from[1], baseline_sd_from = g$baseline_sd_from[1],
    age_from = g$age_from[1])
}))
rownames(all_arms) <- NULL

# ---- simulated patients of two trials ------------------------------------------
# Saper 2017 (exercise, education) and Vibe Fersum 2013 (manual, psychological).
# In each arm:
#   * baseline pain is a beta variable on 0 to 100 and age one on 18 to 65, with
#     the arm's means and SDs; the number of women is the arm's proportion times
#     n. The three are weakly correlated (0.1) through a Gaussian copula;
#   * pain at follow-up is an intercept, plus 0.4 per point of baseline pain, 2
#     for women, 0.1 per year of age and a normal residual, cut at 0 and 100. The
#     slopes are assumptions, the same in every arm. The residual is made
#     uncorrelated with the three in each arm, so that the slopes in the sample
#     are these too, up to the cut at 0. The intercept and the residual SD are
#     solved so that the arm has the reported mean and SD.
slopes <- c(baseline = 0.4, female = 2, age = 0.1)
rho <- 0.1
simulated <- c("Saper 2017", "Vibe Fersum 2013")

beta_ranks <- function(z, lo, hi, mean, sd) {
  m <- (mean - lo) / (hi - lo)
  size <- m * (1 - m) / (sd / (hi - lo))^2 - 1
  x <- lo + (hi - lo) * qbeta((rank(z) - 0.5) / length(z), m * size, (1 - m) * size)
  mean + (x - mean(x)) * sd / sd(x)
}

simulate_arm <- function(a) {
  n <- a$n
  z <- matrix(rnorm(4 * n), n)
  z[, 1:3] <- z[, 1:3] %*% chol(matrix(rho, 3, 3) + diag(1 - rho, 3))
  baseline <- beta_ranks(z[, 1], 0, 100, a$baseline_mean, a$baseline_sd)
  age <- beta_ranks(z[, 2], 18, 65, a$age_mean, a$age_sd)
  female <- as.integer(rank(-z[, 3]) <= round(a$female_mean * n))
  linear <- drop(cbind(baseline, female, age) %*% slopes)
  linear <- linear - mean(linear)
  noise <- as.vector(scale(resid(lm(z[, 4] ~ baseline + female + age))))
  cut_pain <- function(p) pmin(pmax(p[1] + linear + exp(p[2]) * noise, 0), 100)
  fit <- optim(c(a$pain_mean, log(a$pain_sd)), function(p) {
    y <- cut_pain(p)
    (mean(y) - a$pain_mean)^2 + (sd(y) - a$pain_sd)^2
  }, control = list(reltol = 1e-14, maxit = 5000))
  stopifnot(fit$value < 1e-6)
  data.frame(study = a$study, treatment = a$treatment,
             pain = round(cut_pain(fit$par), 1), baseline = round(baseline, 1),
             female = female, age = round(age, 1))
}

set.seed(2026)
is_simulated <- all_arms$study %in% simulated
pain_studies_ipd <- do.call(
  rbind, lapply(which(is_simulated), function(i) simulate_arm(all_arms[i, ])))
pain_studies_ipd <- cbind(pain_studies_ipd[c("study", "treatment")],
                          subject = seq_len(nrow(pain_studies_ipd)),
                          pain_studies_ipd[c("pain", "baseline", "female", "age")])
pain_studies_agd <- all_arms[!is_simulated, ]
rownames(pain_studies_agd) <- NULL

# ---- the simulated patients against the reported summaries ---------------------
for (i in which(is_simulated)) {
  a <- all_arms[i, ]
  d <- pain_studies_ipd[pain_studies_ipd$study == a$study &
                          pain_studies_ipd$treatment == a$treatment, ]
  got <- c(nrow(d), mean(d$pain), sd(d$pain), mean(d$baseline), sd(d$baseline),
           mean(d$female), mean(d$age), sd(d$age))
  want <- unlist(a[c("n", "pain_mean", "pain_sd", "baseline_mean", "baseline_sd",
                     "female_mean", "age_mean", "age_sd")])
  print(rbind(reported = want, simulated = round(got, 3)))
  print(c(coef(lm(pain ~ baseline + female + age, d)), at_floor = mean(d$pain == 0)))
  stopifnot(abs(got - want) < 0.05,
            range(d$pain, d$baseline) >= 0, range(d$pain, d$baseline) <= 100)
}

for (nm in c("pain_studies_ipd", "pain_studies_agd")) {
  save(list = nm, file = file.path("data", paste0(nm, ".rda")), compress = "xz")
}
print(pain_studies_agd[c(1:2, 4:13)])
cat(nrow(pain_studies_agd), "aggregate arms of",
    length(unique(pain_studies_agd$study)), "trials;",
    nrow(pain_studies_ipd), "simulated patients\n")
