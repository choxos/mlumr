# Example data of several fluoride toothpaste trials (count outcome).
#
# Source of every number below: Walsh T, Worthington HV, Glenny AM, Marinho VC,
# Jeroncic A. Fluoride toothpastes of different concentrations for preventing
# dental caries. Cochrane Database of Systematic Reviews 2019, Issue 3,
# CD007868. doi:10.1002/14651858.CD007868.pub3
#
#   * `arms`: the increment of decayed, (missing) and filled permanent teeth,
#     D(M)FT, of children and adolescents: number of children, mean and SD, from
#     the forest plot ("Analysis") or table named in `location`. An arm is what
#     the source pools: all the groups of a study in one concentration band.
#   * `groups`: the baseline of each trial group, from the table of
#     characteristics of the study.
#
# Every fluoride arm of every study is kept, except Di Maggio 1980 (22 children
# with a mean of 1.95 and an SD of 0.21): that SD is far below what a count with
# this mean can have as a sample of independent children. The placebo arms are
# dropped, for illustration only.
#
# Run from the package root:  Rscript data-raw/prepare_caries_studies.R

arms <- read.csv(text = "
study,ppm,n,mean,sd,location
Abrams 1980,1000,761,3.41,2.702,Analysis 8.2
Andlaw 1975,1000,364,3.73,2.8,Analysis 8.2
Biesbrock 2001,1000,1127,1.03,1.81,Analysis 15.2
Biesbrock 2001,1700,2211,0.92,1.81,Analysis 15.2
Biesbrock 2001,2400,1093,0.85,1.82,Analysis 16.2
Blinkhorn 1983,1000,184,2.45,2.37,Analysis 8.2
Brudevold 1966,1000,955,2.59,2.75,Analysis 8.2
Buhe 1984,1000,438,5,3.21,Analysis 8.2
Buhe 1984,1450,421,4.3,2.84,Analysis 9.2
Cahen 1982,1450,1300,1.58,1.28,Analysis 9.2
Conti 1988,1000,1228,1.34,2.13,Analysis 14.2
Conti 1988,1450,1187,1.06,1.9,Analysis 14.2
Fogels 1979,1000,890,4.22,2.93,Analysis 8.2
Fogels 1988,1000,950,1.44,2,Analysis 14.2
Fogels 1988,1450,963,1.22,1.86,Analysis 14.2
Gish 1966,1000,165,3.14,2.65,Analysis 8.2
Glass 1978,1000,178,3.19,3.07,Analysis 8.2
Glass 1983,1000,567,1.55,1.68,Analysis 8.2
Hanachowicz 1984,1450,473,3.21,2.56,Analysis 9.2
Held 1968,1000,32,0.3,1.07,Analysis 8.2
Held 1968a,1000,19,2.6,2.436,Analysis 8.2
Held 1968b,500,14,0.9,1.626,Analysis 7.2
Hodge 1980,1000,194,4.07,2.68,Analysis 8.2
Hodge 1980,1450,403,3.47,2.63,Analysis 9.2
Howat 1978,1000,253,3.2,2.65,Analysis 8.2
Jackson 1967,1000,438,4.58,4.34,Analysis 8.2
James 1967,1000,406,2.252,2.55,Analysis 8.2
Kleber 1996,1000,77,1.06,1.67,Analysis 8.2
Koch 1990,250,203,6,3.3,Analysis 12.2
Koch 1990,1000,418,5.1,3.3,Analysis 12.2
Lind 1974,2400,592,2.47,2.68,Analysis 10.2
Lu 1987,1000,703,2.58,2.86,Analysis 16.2
Lu 1987,2400,1352,2.37,2.66,Analysis 16.2
Marks 1994,1000,1120,2.43,2.22,Table 7
Marks 1994,1450,1116,2.44,2.22,Table 7
Marks 1994,1700,2126,2.195,2.22,Table 7
Marks 1994,2400,1112,2.13,2.22,Table 7
Marthaler 1965,1000,145,2.57,2.13,Analysis 8.2
Marthaler 1965a,1000,42,5.12,3.04,Analysis 8.2
Marthaler 1974,1000,50,3.26,2.64,Analysis 8.2
Mergele 1968,1000,197,3.62,2.25,Analysis 8.2
Mitropolous 1984,250,365,2.45,2.4,Analysis 12.2
Mitropolous 1984,1000,360,2.11,2.14,Analysis 12.2
Muhler 1955,1000,219,0.84,1.584,Analysis 8.2
Muhler 1962,1000,174,4.02,3.3,Analysis 8.2
Muhler 1970,1000,201,1.48,2.18,Analysis 8.2
Naylor 1967,1000,494,4.48,2.74,Analysis 8.2
Naylor 1979,1000,319,4.49,2.81,Analysis 8.2
Peterson 1967,1000,634,3.42,2.67,Analysis 8.2
Peterson 1979,1000,467,1.99,2.35,Analysis 8.2
Reed 1973,250,379,2.14,2.55,Analysis 6.2
Reed 1973,500,387,2.16,2.52,Analysis 7.2
Reed 1973,1000,362,1.94,2.47,Analysis 8.2
Reed 1975,1000,168,1.92,2.06,Analysis 8.2
Ringelberg 1979,1000,370,2.86,2.92,Analysis 8.2
Ripa 1988,1000,1814,1.63,3.5,Analysis 16.2
Ripa 1988,2400,955,1.62,2.01,Analysis 16.2
Rule 1984,1000,460,2.78,3.22,Analysis 8.2
Slack 1967,1000,356,3.27,2.83,Analysis 8.2
Slack 1967a,1000,376,3.64,2.75,Analysis 8.2
Thomas 1966,1000,309,1.61,2.06,Analysis 8.2
Weisenstein 1972,1000,206,2.9,2.31,Analysis 8.2
Zacherl 1970,1000,251,1.69,1.9,Analysis 8.2
Zacherl 1970a,1000,260,3.19,3.06,Analysis 8.2
Zacherl 1972,1000,231,2.89,2.72,Analysis 8.2
Zacherl 1972a,1000,684,2.51,2.68,Analysis 8.2
Zacherl 1973,1000,220,1.68,2.79,Analysis 8.2
Zacherl 1981,1000,1500,2.25,3.03,Analysis 8.2
", strip.white = TRUE)

# base_*: decayed, (missing) and filled surfaces at baseline. base_se is given
# where the source gives a standard error, with base_n the children it is of.
# Ages the source gives in months are divided by 12. Follow-up is the time the
# D(M)FT increment was measured, which is not always the length of the trial.
# Cahen 1982 reports the baseline of its placebo group only; it stands here for
# its fluoride groups.
groups <- read.csv(text = "
study,ppm,group,n_eval,years,age_mean,age_sd,age_lo,age_hi,base_mean,base_sd,base_se,base_n,base_index
Abrams 1980,1000,A,383,3,,,5,12,3.34,,,,DFS
Abrams 1980,1000,B,378,3,,,5,12,3.06,,,,DFS
Andlaw 1975,1000,A,364,3,11.72,0.35,11,12,6.85,4.38,,,DFS
Biesbrock 2001,1000,A,1127,1,9.47,,6,15,5.29,,0.184,1361,DMFS
Biesbrock 2001,1700,B,1129,1,9.47,,6,15,5.49,,0.181,1360,DMFS
Biesbrock 2001,1700,C,1082,1,9.47,,6,15,5.19,,0.178,1359,DMFS
Biesbrock 2001,2400,D,1093,1,9.50,,6,15,5.39,,0.180,1359,DMFS
Blinkhorn 1983,1000,A,184,3,,,11,12,7.83,5.17,,,DMFS
Brudevold 1966,1000,A,335,2,,,7,16,16.88,12.81,,,DFS
Brudevold 1966,1000,B,341,2,,,7,16,14.03,10.16,,,DFS
Brudevold 1966,1000,C,279,2,,,7,16,14.89,10.19,,,DFS
Buhe 1984,1450,A,421,3,12.3,,11,13,17.1,,,,DMFS
Buhe 1984,1000,B,438,3,12.3,,11,13,17.4,,,,DMFS
Cahen 1982,1450,A,632,3,,,6,8,1.4,,,,DMFS
Cahen 1982,1450,B,668,3,,,6,8,1.4,,,,DMFS
Conti 1988,1000,A,1228,3,10.06,,7,14,2.85,3.71,,,DMFS
Conti 1988,1450,B,1187,3,10.06,,7,14,2.82,3.25,,,DMFS
Fogels 1979,1000,A,451,3,,,5,13,4.50,,,,DFS
Fogels 1979,1000,B,439,3,,,5,13,5.08,,,,DFS
Fogels 1988,1000,A,950,3,9.36,1.05,6,11,3.85,3.92,,,DMFS
Fogels 1988,1450,B,963,3,9.40,1.09,6,11,3.55,3.74,,,DMFS
Gish 1966,1000,A,165,3,9.20,,6,14,3.99,,,,DMFS
Glass 1978,1000,A,178,3,9.067,1.434,6,11,3.87,4.22,,,DFS
Glass 1983,1000,A,269,2.5,8.80,1.49,7,11,2.20,2.91,,,DFS
Glass 1983,1000,B,298,2.5,8.65,1.41,7,11,2.04,2.63,,,DFS
Hanachowicz 1984,1450,A,473,3,,,10,12,5.36,,,,DMFS
Held 1968,1000,A,32,3,,,15,16,16.9,,,,DMFS
Held 1968a,1000,A,19,3,,,15,16,11.0,,,,DMFS
Held 1968b,500,A,14,2,15,,,,13.7,,,,DMFS
Hodge 1980,1000,A,194,3,,,11,12,6.97,4.91,,,DMFS
Hodge 1980,1450,B,200,3,,,11,12,7.81,5.76,,,DMFS
Hodge 1980,1450,C,203,3,,,11,12,7.63,6.23,,,DMFS
Howat 1978,1000,A,253,3,,,11,12,7.42,5.92,,,DMFS
Jackson 1967,1000,A,438,3,11.7,,11,12,8.42,,,,DMFS
James 1967,1000,A,406,3,11.35,,11,12,10.73,,,,DMFS
Kleber 1996,1000,A,77,1,10.7,,10,11,4.38,5.35,,,DMFS
Koch 1990,250,A,203,3,,,11,12,9.9,7.0,,,DMFS
Koch 1990,1000,B,209,3,,,11,12,10.6,7.2,,,DMFS
Koch 1990,1000,C,209,3,,,11,12,9.7,6.5,,,DMFS
Lind 1974,2400,A,592,3,9.95,,7,12,5.06,,,,DMFS
Lu 1987,1000,A,703,3,10.22,,7,15,3.89,,0.160,703,DMFS
Lu 1987,2400,B,673,3,10.18,,7,15,4.08,,0.184,673,DMFS
Lu 1987,2400,C,679,3,10.50,,7,15,4.07,,0.186,679,DMFS
Marks 1994,1000,A,1120,3,9.6,,6,14,2.48,3.40,,,DMFS
Marks 1994,1450,B,1116,3,9.6,,6,14,2.52,3.44,,,DMFS
Marks 1994,1700,C,1076,3,9.6,,6,14,2.50,3.76,,,DMFS
Marks 1994,2400,D,1112,3,9.7,,6,14,2.61,3.64,,,DMFS
Marks 1994,1700,E,1050,3,9.7,,6,14,2.46,3.48,,,DMFS
Marthaler 1965,1000,A,145,3,7.6,,6,10,3.19,,,,DMFS
Marthaler 1965a,1000,A,42,3,12.8,,11,14,18.50,,,,DMFS
Marthaler 1974,1000,A,50,6,7.48,,6,9,2.54,,,,DMFS
Mergele 1968,1000,A,197,3,10.88,,10,13,6.42,6.30,,,DMFS
Mitropolous 1984,250,A,365,2.667,,,12,13,7.76,5.67,,,DMFS
Mitropolous 1984,1000,B,360,2.667,,,12,13,7.69,5.71,,,DMFS
Muhler 1955,1000,A,219,1,,,6,15,9.7,,,,DMFS
Muhler 1962,1000,A,174,3,11,,6,18,13.08,,,,DMFS
Muhler 1970,1000,A,201,1,10.33,,5,17,10.71,,0.746,246,DMFS
Naylor 1967,1000,A,494,3,,,11,12,9.45,6.22,,,DMFS
Naylor 1979,1000,A,319,3,11.94,0.3,11,12,8.00,5.92,,,DFS
Peterson 1967,1000,A,323,2,,,9,15,13.65,,,,DMFS
Peterson 1967,1000,B,311,2,,,9,15,13.91,,,,DMFS
Peterson 1979,1000,A,237,2.5,10.323,1.084,8,12,3.04,3.50,,,DFS
Peterson 1979,1000,B,230,2.5,10.403,0.995,8,12,2.85,2.92,,,DFS
Reed 1973,250,A,379,2,9.02,,6,14,3.36,,0.158,531,DMFS
Reed 1973,500,B,387,2,9.00,,6,14,3.39,,0.172,537,DMFS
Reed 1973,1000,C,362,2,9.02,,6,14,3.47,,0.163,513,DMFS
Reed 1975,1000,A,168,2,9.7,,8,13,4.83,,0.256,279,DMFS
Ringelberg 1979,1000,A,184,2.5,11,,10,11,4.21,,0.40,184,DMFS
Ringelberg 1979,1000,B,186,2.5,11,,10,11,3.69,,0.34,186,DMFS
Ripa 1988,1000,A,827,2,11.7,,9,15,3.71,4.00,,,DMFS
Ripa 1988,1000,B,824,2,11.7,,9,15,3.92,4.10,,,DMFS
Ripa 1988,2400,C,858,2,11.7,,9,15,3.91,4.41,,,DMFS
Rule 1984,1000,A,460,2,11.30,1.22,9,12,8.28,,0.25,595,DMFS
Slack 1967,1000,A,356,3,11.958,,,,8.72,,0.281,443,DFS
Slack 1967a,1000,A,376,3,11.608,0.277,11,12,7.18,,0.208,479,DFS
Thomas 1966,1000,A,151,2,11.56,2.33,7,16,10.66,,0.69,151,DFS
Thomas 1966,1000,B,158,2,11.37,2.39,7,16,10.57,,0.57,158,DFS
Weisenstein 1972,1000,A,206,1.75,9.39,,5,15,7.01,,0.387,346,DMFS
Zacherl 1970,1000,A,251,2.5,,,6,9,4.88,,0.24,461,DMFS
Zacherl 1970a,1000,A,260,2.5,,,13,14,23.46,,0.77,408,DMFS
Zacherl 1972,1000,A,231,2,10.22,,6,15,11.40,,0.682,348,DMFS
Zacherl 1972a,1000,A,174,1.667,9.27,,6,16,7.32,,0.550,272,DMFS
Zacherl 1972a,1000,B,175,1.667,9.30,,6,16,7.19,,0.465,272,DMFS
Zacherl 1972a,1000,C,151,1.667,9.40,,6,16,6.79,,0.429,256,DMFS
Zacherl 1972a,1000,D,184,1.667,9.30,,6,16,7.05,,0.426,301,DMFS
Zacherl 1973,1000,A,220,2,8.89,,5,13,8.37,,0.392,344,DMFS
Zacherl 1981,1000,A,760,3,8.95,,6,14,6.06,,0.223,1328,DMFS
Zacherl 1981,1000,B,740,3,8.93,,6,14,5.65,,0.206,1327,DMFS
", strip.white = TRUE)

key <- function(d) paste(d$study, d$ppm)
stopifnot(!anyDuplicated(key(arms)), setequal(key(arms), key(groups)))

# ---- what the source does not report ------------------------------------------
# Mean age: the middle of the reported range.
# SD of age: the range times the mean ratio of SD to range over the groups that
# report both. Slack 1967 and Held 1968b report no range: their children are
# taken to span one year, as in their sister studies (Slack 1967a, Held 1968).
# SD of the baseline surfaces: from a reported standard error, or else from the
# regression of log SD on log mean over the groups with an SD, the device the
# source uses for the SDs of increments.
groups$age_mean_from <- ifelse(is.na(groups$age_mean), "range", "reported")
groups$age_sd_from <- ifelse(is.na(groups$age_sd), "derived", "reported")
groups$baseline_mean_from <- ifelse(groups$study == "Cahen 1982",
                                    "placebo group", "reported")
groups$baseline_sd_from <- ifelse(
  is.na(groups$base_sd) & is.na(groups$base_se), "derived", "reported")

span <- ifelse(is.na(groups$age_lo), 1, groups$age_hi - groups$age_lo)
ratio <- mean(groups$age_sd / span, na.rm = TRUE)
groups$age_mean <- ifelse(is.na(groups$age_mean),
                          (groups$age_lo + groups$age_hi) / 2, groups$age_mean)
groups$age_sd <- ifelse(is.na(groups$age_sd), ratio * span, groups$age_sd)

from_se <- !is.na(groups$base_se)
groups$base_sd[from_se] <- (groups$base_se * sqrt(groups$base_n))[from_se]
sd_fit <- lm(log(base_sd) ~ log(base_mean), data = groups)
no_sd <- is.na(groups$base_sd)
groups$base_sd[no_sd] <- exp(predict(sd_fit, groups[no_sd, ]))

# ---- one row per arm: pool the groups of an arm --------------------------------
pool_mean <- function(n, m) sum(n * m) / sum(n)
pool_sd <- function(n, m, s) {
  sqrt((sum((n - 1) * s^2) + sum(n * (m - pool_mean(n, m))^2)) / (sum(n) - 1))
}
bands <- c("250" = "250 ppm", "500" = "440 to 550 ppm",
           "1000" = "1000 to 1250 ppm", "1450" = "1450 to 1500 ppm",
           "1700" = "1700 to 2200 ppm", "2400" = "2400 to 2800 ppm")
# The source derived these increment SDs itself (not reported by the trials).
sd_by_source <- c("Abrams 1980", "Fogels 1979", "Held 1968", "Held 1968a",
                  "Held 1968b", "Muhler 1955")
rows <- lapply(seq_len(nrow(arms)), function(i) {
  a <- arms[i, ]
  g <- groups[key(groups) == key(a), ]
  data.frame(
    study = a$study, treatment = paste0("F", a$ppm),
    band = bands[[as.character(a$ppm)]], n = a$n,
    r = round(a$mean * a$n), E = round(a$n * g$years[1], 1), years = g$years[1],
    dmft_mean = a$mean, dmft_sd = a$sd,
    dmft_sd_from = if (a$study %in% sd_by_source) "derived" else "reported",
    age_mean = round(pool_mean(g$n_eval, g$age_mean), 2),
    age_sd = round(pool_sd(g$n_eval, g$age_mean, g$age_sd), 2),
    baseline_mean = round(pool_mean(g$n_eval, g$base_mean), 2),
    baseline_sd = round(pool_sd(g$n_eval, g$base_mean, g$base_sd), 2),
    baseline_index = g$base_index[1],
    age_mean_from = g$age_mean_from[1], age_sd_from = g$age_sd_from[1],
    baseline_mean_from = g$baseline_mean_from[1],
    baseline_sd_from = g$baseline_sd_from[1])
})
all_arms <- do.call(rbind, rows)
stopifnot(all_arms$dmft_sd^2 > all_arms$dmft_mean)  # room for a count

# ---- simulated patients of two studies -----------------------------------------
# Reed 1973 (250, 500 and 1000 ppm, 2 years) and Fogels 1988 (1000 and 1500 ppm,
# 3 years). In each arm:
#   * age: a beta variable on the reported range (to the end of its last year);
#     baseline surfaces: a gamma variable rounded to a count; both with the arm's
#     mean and SD, correlated 0.4 through a Gaussian copula;
#   * count: negative binomial, its log rate per year linear in age (rate ratio
#     1.05 per year of age) and baseline surfaces (1.04 per surface), the
#     same in every arm. The intercept and the dispersion of the arm are solved
#     from the reported mean and SD of the increment;
#   * the counts are then moved by single units until the arm has the reported
#     total, mean and SD to the reported decimals.
beta_age <- log(1.05)
beta_baseline <- log(1.04)
rho <- 0.4
simulated <- c("Reed 1973", "Fogels 1988")

# Move non-negative integers by one unit at a time until they have the total
# round(mean * n) and the SD `sd` to two decimals.
match_counts <- function(x, mean, sd) {
  target <- round(mean * length(x))
  while (sum(x) != target) {
    step <- sign(target - sum(x))
    i <- sample(which(x + step >= 0), 1)
    x[i] <- x[i] + step
  }
  while (abs(sd(x) - sd) >= 0.005) {
    i <- sample(length(x), 1)                       # one up
    j <- sample(which(x > 0 & seq_along(x) != i), 1) # one down
    y <- x
    y[i] <- y[i] + 1
    y[j] <- y[j] - 1
    if (abs(sd(y) - sd) < abs(sd(x) - sd)) x <- y
  }
  x
}

simulate_arm <- function(a) {
  g <- groups[key(groups) == paste(a$study, sub("F", "", a$treatment)), ]
  n <- a$n
  z1 <- rnorm(n)
  z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(n)
  # Ranks in place of draws: the margins are then exact up to the grid of n.
  u1 <- (rank(z1) - 0.5) / n
  u2 <- (rank(z2) - 0.5) / n
  width <- g$age_hi + 1 - g$age_lo
  m <- (a$age_mean - g$age_lo) / width
  size <- m * (1 - m) / (a$age_sd / width)^2 - 1
  age <- g$age_lo + width * qbeta(u1, m * size, (1 - m) * size)
  baseline <- round(qgamma(u2, shape = (a$baseline_mean / a$baseline_sd)^2,
                           rate = a$baseline_mean / a$baseline_sd^2))
  baseline <- match_counts(baseline, a$baseline_mean, a$baseline_sd)
  mu <- exp(beta_age * age + beta_baseline * baseline)
  mu <- mu * a$dmft_mean / mean(mu)                 # solves the intercept
  phi <- mean(mu^2) / (a$dmft_sd^2 - var(mu) - mean(mu))
  dmft <- match_counts(rnbinom(n, mu = mu, size = phi), a$dmft_mean, a$dmft_sd)
  data.frame(study = a$study, treatment = a$treatment, dmft = as.integer(dmft),
             years = a$years, age = round(age, 2),
             baseline = as.integer(baseline))
}

# Reed 1973 first, so that the treatments are numbered from the lowest band up.
set.seed(2026)
is_simulated <- all_arms$study %in% simulated
sim_rows <- which(is_simulated)[order(match(all_arms$study[is_simulated],
                                            simulated))]
caries_studies_ipd <- do.call(
  rbind, lapply(sim_rows, function(i) simulate_arm(all_arms[i, ])))
caries_studies_ipd <- cbind(caries_studies_ipd[c("study", "treatment")],
                            subject = seq_len(nrow(caries_studies_ipd)),
                            caries_studies_ipd[c("dmft", "years", "age",
                                                 "baseline")])
caries_studies_agd <- all_arms[!is_simulated, ]
rownames(caries_studies_agd) <- NULL

# ---- the simulated patients against the reported summaries ---------------------
for (i in sim_rows) {
  a <- all_arms[i, ]
  d <- caries_studies_ipd[caries_studies_ipd$study == a$study &
                            caries_studies_ipd$treatment == a$treatment, ]
  got <- c(nrow(d), mean(d$dmft), sd(d$dmft), mean(d$age), sd(d$age),
           mean(d$baseline), sd(d$baseline))
  want <- unlist(a[c("n", "dmft_mean", "dmft_sd", "age_mean", "age_sd",
                     "baseline_mean", "baseline_sd")])
  print(rbind(reported = want, simulated = round(got, 3)))
  stopifnot(abs(got - want) < 0.011)
}

for (nm in c("caries_studies_ipd", "caries_studies_agd")) {
  save(list = nm, file = file.path("data", paste0(nm, ".rda")), compress = "xz")
}
cat(nrow(caries_studies_agd), "aggregate arms of",
    length(unique(caries_studies_agd$study)), "studies;",
    nrow(caries_studies_ipd), "simulated children\n")
print(table(all_arms$treatment))
