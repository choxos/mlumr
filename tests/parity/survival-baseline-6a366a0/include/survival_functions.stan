// Shared survival likelihood / hazard / standardization helpers for the
// ML-UMR parametric survival models (mlumr_survival_{spfa,relaxed}.stan).
//
// Distribution codes (integer `dist`, multinma-style dispatch):
//   1 = Exponential (PH)   4 = Exponential (AFT)   7 = Log-logistic (AFT)
//   2 = Weibull (PH)       5 = Weibull (AFT)        8 = Gamma (AFT)
//   3 = Gompertz (PH)      6 = Log-normal (AFT)     9 = Generalized Gamma (AFT)
//
// `aux` is the (positive) shape/scale parameter where one exists; `aux2` is the
// second shape for the generalized gamma. For exponential families they are
// unused placeholders (value 1).
//
// Censoring status codes (Surv-derived; see R/survival.R .get_surv_data()):
//   0 = right-censored   1 = event   2 = left-censored   3 = interval-censored
// For interval censoring `time` is the upper bound and `start_time` the lower
// bound. `delay_time > 0` flags left truncation (delayed entry).

// The largest logarithm whose exponential a double can hold: exp() of
// anything above this is infinite. Branches that ask whether an exponential
// overflows must test the logarithm against this rather than form the
// exponential and call is_inf() on it. An exponential built only to be asked
// that question still goes on the autodiff tape, and the reverse sweep visits
// every node it holds: exp()'s callback adds `adjoint * value` to its input's
// adjoint, and an unused node's adjoint is zero, so 0 * inf is NaN and the
// NaN reaches the gradient of a log density whose value came back finite.
// A Gamma of shape 1 at eta = -710 over (1, 1 + 2^-52] returned a log
// likelihood of -4.96e292 with a gradient of NaN for exactly that reason.
real log_double_max() {
  return 709.782712893384;
}

// Minus a cumulative hazard given its logarithm: the log survival of the
// closed-form families. Above log_double_max() the cumulative hazard is
// infinite and the answer is -inf, returned as a constant. Forming exp() there
// would put an infinite node on the autodiff tape, and when that -inf is one
// term of a log_sum_exp over integration points, the term carries zero weight
// and the reverse sweep multiplies that zero by infinity: a censored
// comparator observation with integration points at eta = 0 and eta = 712 had
// a finite log likelihood and a NaN gradient.
real neg_exp_cumhaz(real log_ch) {
  if (log_ch > log_double_max()) return negative_infinity();
  return -exp(log_ch);
}

// log of the regularized upper incomplete gamma Q(k, x), evaluated entirely on
// the log scale by Legendre's continued fraction:
//
//   Q(k, x) = exp(-x + k log x - lgamma(k)) * CF(k, x),
//   CF(k, x) = 1 / (x+1-k - 1(1-k)/(x+3-k - 2(2-k)/(x+5-k - ...))),
//
// where CF is an O(1/x) quantity. It is the exponential prefactor that
// underflows, not the continued fraction, so keeping the prefactor as a log
// leaves the result finite wherever log Q(k, x) is itself representable.
//
// Used only beyond k + max(1, sqrt(k)) at shapes up to 500, and beyond 1.2 k
// above that, where the fraction is safely in its tail regime.
//
// The loop must not stop on the value alone. At a whole-number shape k the
// partial numerator a_k = -k (k - k) is exactly zero, so the fraction's value
// terminates there and every later step multiplies h by exactly 1, but the
// derivative in k does not terminate: d a_i / dk = i is not zero. Stopping at
// that step dropped the rest of the derivative, and a right-censored Gamma at
// t = 3, eta = 0 and shape 1 (the shape a zero initialization gives) had a
// shape gradient of 1.9425 where quadrature gives 1.9379. The loop therefore
// also runs the same recurrence at k + 0.5, which is never a whole number when
// k is, and stops only when both have converged. When k + 0.5 is the whole
// number, k is not, and its own test is the informative one.
real log_gamma_q_cf_factor(real k, real x) {
  real tiny = 1e-300;
  real k_s = k + 0.5;
  real b = x + 1 - k;
  real b_s = x + 1 - k_s;
  real c = inv(tiny);
  real c_s = c;
  real d = inv(b);
  real d_s = inv(b_s);
  real h = d;
  for (i in 1 : 300) {
    real an = -i * (i - k);
    real an_s = -i * (i - k_s);
    real del;
    real del_s;
    b += 2;
    b_s += 2;
    d = an * d + b;
    if (abs(d) < tiny) {
      d = tiny;
    }
    c = b + an / c;
    if (abs(c) < tiny) {
      c = tiny;
    }
    d = inv(d);
    del = d * c;
    h *= del;
    d_s = an_s * d_s + b_s;
    if (abs(d_s) < tiny) {
      d_s = tiny;
    }
    c_s = b_s + an_s / c_s;
    if (abs(c_s) < tiny) {
      c_s = tiny;
    }
    d_s = inv(d_s);
    del_s = d_s * c_s;
    if (abs(del - 1) < 1e-14 && abs(del_s - 1) < 1e-14) {
      break;
    }
  }
  return log(h);
}

real log_gamma_q_cf(real k, real x) {
  return -x + k * log(x) - lgamma(k) + log_gamma_q_cf_factor(k, x);
}

// Log of the regularized lower incomplete gamma P(k, x), using its convergent
// series without first forming x. This keeps left-tail probabilities finite
// when log(x) is representable but x itself underflows to zero.
real log_gamma_p_series(real k, real log_x) {
  // Terms are accumulated relative to the first, whose 1/k is folded into
  // lgamma(k + 1) at the end. Carrying the -log(k) inside the sum instead and
  // finishing with -lgamma(k) forms a difference of two quantities that both
  // grow like -log(k) as the shape shrinks: at k = 1e-18 each is 41.4465, the
  // rounding in their difference is about 9.2e-15, and the answer being sought
  // is k * log_x = -1e-15. The difference therefore came out as exactly 0, and
  // the caller read that as a survival of zero, putting an artificial
  // zero-likelihood wall in a region the sampler can reach: aux2 is declared
  // only `<lower=0>`. This form has no such subtraction and agrees with the R
  // helper, which uses lgamma(k + 1) for the same reason.
  real log_term = 0;
  real log_total = 0;
  for (i in 1 : 300) {
    log_term += log_x - log(k + i);
    log_total = log_sum_exp(log_total, log_term);
    if (exp(log_term - log_total) < 1e-14) {
      break;
    }
  }
  return -exp(log_x) + k * log_x - lgamma(k + 1) + log_total;
}

// Generalized Gamma log density (Lawless parameterization).
real gengamma_lpdf(real y, real mu, real sigma, real k) {
  real Q = pow(k, -0.5);
  real z = Q * (log(y) - mu) / sigma;
  real log_w = log(k) + z;
  return -log(sigma) - log(y) - 0.5 * log(k) * (1 - 2 * k)
         + k * z - exp(log_w) - lgamma(k);
}

// Log upper standard-normal tail, log Phi(-z).
//
// Written through the symmetry Phi(-z) = 1 - Phi(z) rather than by calling
// std_normal_lccdf() directly, because Stan's two normal tail functions are not
// equally well conditioned: std_normal_lccdf(z) already carries a relative error
// of 5e-4 at z = 8 and UNDERFLOWS TO -inf at z = 8.5, where the true value is a
// perfectly representable -39.2, while std_normal_lcdf() is exact to 2.5e-16 out
// to z = -300. Using the accurate one on the reflected argument therefore costs
// nothing and removes a band in which the log-normal likelihood was silently
// truncated: a right-censored observation whose (log t - eta) / sigma landed
// above 8.5 contributed -inf and the proposal was rejected, and the marginal
// hazard generated quantities became inf or NaN. Verified against the reference
// normal tail over z in [1, 300]: maximum relative error 2.7e-16.
real log_std_normal_surv(real z) {
  return std_normal_lcdf(-z);
}

// Log inverse Mills ratio log[phi(z) / Phi(-z)], the standard-normal hazard.
// The infinite-z limit is taken explicitly: both terms are -inf there and their
// difference would be NaN, whereas the hazard diverges. An infinite z is
// reachable whenever a tiny scale parameter divides the standardized time.
real log_std_normal_hazard(real z) {
  if (is_inf(z) && z > 0) return positive_infinity();
  // Above z = 20, the asymptotic series for the inverse Mills ratio, which is
  // the same one the R helper uses so the two agree exactly. The difference
  // below subtracts two quantities that both grow like z^2/2, and that
  // cancellation is what a large z destroys: at z = 1e4 the difference is
  // already wrong in the tenth digit, at 1e6 in the sixth, and at 1e8 it
  // returns 18 where the true value is 18.420680743952, because 5e15 has no
  // representable neighbors 18.42 apart. Checked against the continued
  // fraction z + 1/(z + 2/(z + 3/(z + ...))), which the series matches to
  // every printed digit from z = 1e3 upward. A tiny scale parameter dividing
  // the standardized time is what makes z that large, and the declaration
  // permits it.
  if (z > 20) {
    real iz2 = 1 / square(z);
    return log(z) + log1p(iz2 * (1 + iz2 * (-2 + iz2 * (10 - 74 * iz2))));
  }
  return std_normal_lpdf(z) - log_std_normal_surv(z);
}

// ---- Incomplete gamma at shapes above 500 ----------------------------------
//
// Above a shape of 500 the two log tails, log P(k, x) and log Q(k, x), come
// from the functions below, whose derivatives in k and x are those of their
// own formulas. Stan's gamma_p() and gamma_q() have no usable shape
// derivative there: NaN from about k = 400 in the central region x near k,
// which is where a generalized gamma with a small Q = 1 / sqrt(k) puts every
// observation. Below 500 nothing here is called, and every shape at or below
// 500 keeps the routes further down.
//
// Each function takes u = log(x / k) and z = sqrt(k) u. The generalized
// gamma reaches its tails through its standardized log time z = (log t -
// eta) / sigma, with u = z / sqrt(k), so passing z itself keeps the leading
// term a function of z alone and its derivative in k at fixed z free of the
// cancellation between the two partial derivatives that a route through x
// would form. The gamma passes z = sqrt(k) u.
//
// Three regions of lambda = x / k:
//   * lambda < 0.8: the lower series, stopped on a bound of what it omits;
//   * lambda > 1.2: the upper continued fraction;
//   * otherwise: Temme's uniform expansion.
// Both log prefactors are written through Stirling's remainder and
// k (e^u - 1 - u) = z^2 sc(u) / 2, so no difference of two quantities of size
// k log k is formed. At the two band edges the expansion and its neighbors
// agree in value and in both partial derivatives to rounding (checked
// against 256-bit references over shapes from 500 to 1e8), so the routes are
// joined without a blend.

// lgamma(k) - (k - 1/2) log(k) + k - log(2 pi) / 2 for k above 500, where the
// next term of the series, 1 / (1188 k^9), is below 1e-27.
real stirling_remainder(real k) {
  real ik2 = inv_square(k);
  return (1.0 / 12 - ik2 * (1.0 / 360 - ik2 * (1.0 / 1260 - ik2 / 1680))) / k;
}

// sc(u) = 2 (e^u - 1 - u) / u^2, which is 1 at u = 0. Below |u| = 0.5 by its
// Taylor series, sum 2 u^n / (n + 2)! to n = 16, whose remainder is below
// 1e-21 there; the difference expm1(u) - u loses digits as u shrinks.
real expm1mx_scaled(real u) {
  if (abs(u) < 0.5) {
    real s = 0;
    real a = 2 / 6402373705728000.0;     // 2 / 18!
    for (i in 0:16) {
      s = s * u + a;
      a *= 18 - i;
    }
    return s;
  }
  return 2 * (expm1(u) - u) / square(u);
}

// erfcx(y) = exp(y^2) erfc(y) for y >= 20 by its asymptotic series; the
// eleventh term is below 1e-23 of the first there.
real erfcx_large(real y) {
  real iy2 = inv(2 * square(y));
  real term = 1;
  real s = 1;
  for (n in 1:10) {
    term *= -(2 * n - 1) * iy2;
    s += term;
  }
  return s / (y * sqrt(pi()));
}

// Temme's expansion (DLMF 8.12.3, 8.12.4):
//   Q(k, x) = erfc(zeta / sqrt(2)) / 2 + R,  P(k, x) = erfc(-zeta / sqrt(2)) / 2 - R,
//   R = exp(-zeta^2 / 2) / sqrt(2 pi k) * sum_{n = 0..4} c_n(eta) k^(-n),
// with eta = u sqrt(sc(u)), signed as u, and zeta = sqrt(k) eta = z sqrt(sc(u)).
// The c_n are their Taylor series in eta (the recursion of DLMF 8.12.9),
// summed to 16, 14, 12, 10 and 8 terms; for |eta| up to 0.22, the band's
// edge, the first omitted term of each is below 1e-17 of c_0. The smaller
// tail is formed directly, scaled by exp(-zeta^2 / 2) once that underflows,
// and the larger as log1m_exp() of it.
real log_gamma_tail_temme(real k, real u, real z, int upper_tail) {
  array[16] real c0 = {-0.33333333333333331, 0.083333333333333329,
                       -0.014814814814814821, 0.0011574074074074071,
                       0.00035273368606701942, -0.00017875514403292183,
                       3.919263178522439e-05, -2.185448510679992e-06,
                       -1.85406221071516e-06, 8.2967113409530886e-07,
                       -1.7665952736826081e-07, 6.7078535434014992e-09,
                       1.0261809784240309e-08, -4.3820360184533529e-09,
                       9.1476995822367912e-10, -2.5514193994946255e-11};
  array[14] real c1 = {-0.0018518518518518526, -0.0034722222222222238,
                       0.0026455026455026462, -0.00099022633744855963,
                       0.00020576131687242803, -4.018775720164609e-07,
                       -1.809855033448998e-05, 7.6491609160811132e-06,
                       -1.6120900894563446e-06, 4.6471278028074348e-09,
                       1.3786334469157209e-07, -5.752545603517706e-08,
                       1.1951628599778149e-08, -1.7543241719747653e-11};
  array[12] real c2 = {0.0041335978835978842, -0.0026813271604938273,
                       0.00077160493827160533, 2.0093878600823043e-06,
                       -0.00010736653226365161, 5.2923448829120152e-05,
                       -1.2760635188618733e-05, 3.4235787340961378e-08,
                       1.372195730906293e-06, -6.2989921383800569e-07,
                       1.4280614206064242e-07, -2.0477098421990861e-10};
  array[10] real c3 = {0.00064943415637860099, 0.00022947209362139919,
                       -0.0004691894943952557, 0.00026772063206283885,
                       -7.5618016718839766e-05, -2.3965051138672968e-07,
                       1.1082654115347304e-05, -5.6749528269915974e-06,
                       1.4230900732435887e-06, -2.7861080291528153e-11};
  array[8] real c4 = {-0.00086188829091671183, 0.00078403922172006683,
                      -0.00029907248030319018, -1.463845257884342e-06,
                      6.6414982154651246e-05, -3.9683650471794347e-05,
                      1.1375726970678419e-05, 2.5074972262375329e-10};
  real sc = sqrt(expm1mx_scaled(u));
  real eta = u * sc;
  real zeta = z * sc;
  real ik = inv(k);
  real p0 = 0;
  real p1 = 0;
  real p2 = 0;
  real p3 = 0;
  real p4 = 0;
  real pre;
  // The sign is a constant on the tape: abs() would have a zero derivative
  // at zeta = 0 exactly, which is x = k, and drop the leading term's slope.
  real sgn = zeta >= 0 ? 1 : -1;
  real y = sgn * zeta / sqrt(2);
  real log_small;
  for (i in 1:16) p0 = p0 * eta + c0[17 - i];
  for (i in 1:14) p1 = p1 * eta + c1[15 - i];
  for (i in 1:12) p2 = p2 * eta + c2[13 - i];
  for (i in 1:10) p3 = p3 * eta + c3[11 - i];
  for (i in 1:8) p4 = p4 * eta + c4[9 - i];
  pre = (p0 + ik * (p1 + ik * (p2 + ik * (p3 + ik * p4)))) / sqrt(2 * pi() * k);
  // The smaller tail is Q where zeta >= 0 and P otherwise.
  if (y < 20) {
    log_small = log(0.5 * erfc(y) + sgn * exp(-0.5 * square(zeta)) * pre);
  } else {
    log_small = -0.5 * square(zeta) + log(0.5 * erfcx_large(y) + sgn * pre);
  }
  if ((upper_tail == 1) == (zeta >= 0)) return log_small;
  return log1m_exp(log_small);
}

// log P(k, x) by its series sum_j t_j, t_0 = 1, t_j = t_{j-1} x / (k + j),
// for lambda below 0.8, where every ratio is below 0.8. It stops once the
// omitted terms are bounded by 1e-17 of the sum: with r = x / (k + n + 1),
// they sum to at most t_n r / (1 - r). The shape derivative of t_j is
// -t_j W_j with W_j = sum_{i <= j} 1 / (k + i), and its omitted part is at
// most t_n (W_n r / (1 - r) + r / ((1 - r)^2 (k + n + 1))), held to 1e-17 of
// sum_j t_j W_j.
real log_gamma_p_series_large(real k, real u, real z) {
  real x = exp(log(k) + u);
  real term = 1;
  real total = 1;
  real w = 0;
  real dtotal = 0;
  for (n in 1:1000) {
    real r;
    term *= x / (k + n);
    w += inv(k + n);
    total += term;
    dtotal += term * w;
    r = x / (k + n + 1);
    if (term * r / (1 - r) <= 1e-17 * total
        && term * (w * r / (1 - r) + r / (square(1 - r) * (k + n + 1)))
             <= 1e-17 * dtotal)
      break;
  }
  return -0.5 * square(z) * expm1mx_scaled(u) - 0.5 * log(2 * pi() * k)
         - stirling_remainder(k) + log(total);
}

// log Q(k, x) by the continued fraction for lambda above 1.2, where it
// converges in at most 19 steps for any shape above 500. The prefactor
// -x + k log(x) - lgamma(k) is written as above.
real log_gamma_q_cf_large(real k, real u, real z) {
  return -0.5 * square(z) * expm1mx_scaled(u) + 0.5 * log(k / (2 * pi()))
         - stirling_remainder(k) + log_gamma_q_cf_factor(k, exp(log(k) + u));
}

// log Q(k, x) when upper_tail is 1 and log P(k, x) when it is 0, for k above
// 500, from u = log(x / k) and z = sqrt(k) u. At x = 0 (t = 0) and where x
// overflows the answers are those of the routes for smaller shapes: survival
// 1 and 0.
real log_gamma_tail_large(real k, real u, real z, int upper_tail) {
  if (is_inf(u) && u < 0) return upper_tail ? 0 : negative_infinity();
  if (log(k) + u > log_double_max()) return upper_tail ? negative_infinity() : 0;
  if (u < -0.2231435513142097) {         // log(0.8)
    real log_p = log_gamma_p_series_large(k, u, z);
    return upper_tail ? log1m_exp(log_p) : log_p;
  }
  if (u > 0.1823215567939546) {          // log(1.2)
    real log_q = log_gamma_q_cf_large(k, u, z);
    return upper_tail ? log_q : log1m_exp(log_q);
  }
  return log_gamma_tail_temme(k, u, z, upper_tail);
}

// The gamma and generalized gamma kernels above a shape of 500. The gamma
// passes its shape and log x = log t - eta; the generalized gamma its second
// shape and z = (log t - eta) / sigma. The densities are the same Stirling
// forms: for the gamma, (k - 1) log x - x - lgamma(k) - eta, and for the
// generalized gamma, -log(sigma) - log(t) - log(2 pi) / 2 - stirling(k)
// - z^2 sc(u) / 2.
real log_gamma_shape_tail_large(real k, real log_x, int upper_tail) {
  real u = log_x - log(k);
  return log_gamma_tail_large(k, u, sqrt(k) * u, upper_tail);
}

real log_gamma_density_large(real k, real log_x, real eta) {
  real u = log_x - log(k);
  return -0.5 * k * square(u) * expm1mx_scaled(u) + 0.5 * log(k / (2 * pi()))
         - stirling_remainder(k) - log_x - eta;
}

real log_gengamma_density_large(real log_t, real z, real sigma, real k) {
  return -log(sigma) - log_t - 0.5 * log(2 * pi()) - stirling_remainder(k)
         - 0.5 * square(z) * expm1mx_scaled(z / sqrt(k));
}

real log_gengamma_tail_large(real z, real k, int upper_tail) {
  return log_gamma_tail_large(k, z / sqrt(k), z, upper_tail);
}

// Log hazards: the continued fraction's own form where it applies, the
// density over the survival otherwise.
real log_gamma_haz_large(real t, real eta, real k) {
  real log_x = log(t) - eta;
  if (log_x - log(k) > 0.1823215567939546)
    return -log(t) - log_gamma_q_cf_factor(k, exp(log_x));
  return log_gamma_density_large(k, log_x, eta)
         - log_gamma_shape_tail_large(k, log_x, 1);
}

real log_gengamma_haz_large(real t, real eta, real sigma, real k) {
  real z = (log(t) - eta) / sigma;
  if (z / sqrt(k) > 0.1823215567939546)
    return -log(sigma) - log(t) - 0.5 * log(k)
           - log_gamma_q_cf_factor(k, exp(log(k) + z / sqrt(k)));
  return log_gengamma_density_large(log(t), z, sigma, k)
         - log_gengamma_tail_large(z, k, 1);
}

// Below x = k + max(1, sqrt(k)) the lower incomplete gamma comes from the
// package's own series rather than from Stan's gamma_p() and gamma_q(). The
// values agree, but the shape derivatives Stan supplies for those two
// functions do not: for a right-censored Gamma of shape 7 at t = 8 and eta = 0
// the gradient was 1.2 percent away from a central difference, and of shape
// 20 at t = 3 by 0.4 percent, while the series differentiates term by term
// and agrees to 1e-9. Its terms are x / (k + i) times the one before, so it
// converges in this region; the 300 terms it allows suffice up to a shape of
// about 500, and above that the functions for large shapes take over.
int gamma_series_shape_ok(real k) {
  return k <= 500;
}

real log_gamma_cdf_from_log_x(real k, real log_x) {
  if (log_x > log_double_max()) return 0;
  if (!gamma_series_shape_ok(k)) return log_gamma_shape_tail_large(k, log_x, 0);
  real x = exp(log_x);
  if (x <= k + fmax(1, sqrt(k))) return log_gamma_p_series(k, log_x);
  return log1m_exp(log_gamma_q_cf(k, x));
}

real log_gamma_surv_from_log_x(real k, real log_x) {
  if (log_x > log_double_max()) return negative_infinity();
  if (!gamma_series_shape_ok(k)) return log_gamma_shape_tail_large(k, log_x, 1);
  real x = exp(log_x);
  // `exp(log_x)` underflows to zero below about -745, and `gamma_q(k, 0)` is
  // exactly 1, so the survival comes back as certain and a censored
  // observation contributes nothing. That is wrong whenever the shape is
  // small, because the survival depends on `x^k`, which is `exp(k * log_x)`
  // and stays of order one however far `log_x` has gone: at `k = 1e-6` and
  // `log_x = -1013.8` the survival is 0.0010127, not 1. The series reads
  // `log_x` directly and never forms `x`, so it is unaffected. A genuine
  // `log_x` of negative infinity, which is `t = 0`, still means survival 1.
  // The series takes over from -700, before `x` underflows: gamma_q()'s
  // derivative in `x` grows as `x^(k - 1)` and overflows at a small shape
  // while `x` is still positive.
  if (log_x < -700 && !is_inf(log_x)) {
    real log_p = log_gamma_p_series(k, log_x);
    if (log_p >= 0) return negative_infinity();
    return log1m_exp(log_p);
  }
  if (x > k + fmax(1, sqrt(k))) return log_gamma_q_cf(k, x);
  // The survival is 1 - P, which cancels when P is near 1: at shape 1e-12
  // and x = 1, P is 1 - 2.2e-13 and the difference kept two digits. Stan's
  // gamma_q() forms the small survival directly, and the region where P
  // exceeds 0.999 below the tail threshold is that of shapes under about 0.01,
  // where its shape derivative agreed with a central difference to 1e-9.
  {
    real log_p = log_gamma_p_series(k, log_x);
    if (log_p < -1e-3) return log1m_exp(log_p);
  }
  return log(gamma_q(k, x));
}

// Log survival function log S(t | eta) for a single observation.
real log_surv_scalar(int dist, real t, real eta, real aux, real aux2) {
  if (dist == 1) return neg_exp_cumhaz(log(t) + eta);              // Exp PH
  else if (dist == 2) return neg_exp_cumhaz(aux * log(t) + eta);  // Weibull PH
  else if (dist == 3)                                               // Gompertz PH
    return neg_exp_cumhaz(eta - log(aux) + aux * t + log1m_exp(-aux * t));
  else if (dist == 4) return neg_exp_cumhaz(log(t) - eta);         // Exp AFT
  else if (dist == 5) return neg_exp_cumhaz(aux * (log(t) - eta)); // Weibull AFT
  else if (dist == 6) return log_std_normal_surv((log(t) - eta) / aux); // Log-normal
  else if (dist == 7) return -log1p_exp(aux * (log(t) - eta));     // Log-logistic
  else if (dist == 8) return log_gamma_surv_from_log_x(aux, log(t) - eta); // Gamma
  else {                                                            // Gen. Gamma
    if (aux2 > 500)
      return log_gengamma_tail_large((log(t) - eta) / aux, aux2, 1);
    real Q = inv(sqrt(aux2));
    // Form the incomplete-gamma argument in LOG space. Building `w` directly
    // overflows to +inf whenever Q * (log t - eta) / aux is large, which happens
    // routinely at random inits (small `aux` divides the exponent) and killed
    // whole chains with
    //   "boost::math::tgamma: Series evaluation exceeded 1000000 iterations".
    real log_w = Q * (log(t) - eta) / aux + log(aux2);
    return log_gamma_surv_from_log_x(aux2, log_w);
  }
}

// Closed-form log hazard log h(t | eta); returns 0 for dists handled via lpdf
// (6, 8, 9); callers needing those use log_haz_full().
real log_haz_scalar(int dist, real t, real eta, real aux, real aux2) {
  if (dist == 1) return eta;                                        // Exp PH
  else if (dist == 2) return log(aux) + (aux * log(t) + eta) - log(t); // Weibull PH
  else if (dist == 3) return eta + aux * t;                         // Gompertz PH
  else if (dist == 4) return -eta;                                  // Exp AFT
  else if (dist == 5) return log(aux) + aux * (log(t) - eta) - log(t); // Weibull AFT
  else if (dist == 7) return log(aux) - log(t)
                              - log1p_exp(-aux * (log(t) - eta));   // Log-logistic
  else return 0;                                                    // 6, 8, 9 via lpdf
}

// Log hazard for all distributions (log h = log f - log S for the lpdf-based
// families), written so the tail cancellation between those two terms is taken
// analytically rather than numerically. This is live likelihood code: it is the
// event contribution under delayed entry in surv_ll_status(), and the numerator
// of the population-standardized hazard in log_mean_haz().
real log_haz_full(int dist, real t, real eta, real aux, real aux2) {
  if (dist == 6) {
    real z = (log(t) - eta) / aux;
    return log_std_normal_hazard(z) - log(aux) - log(t);
  } else if (dist == 8) {
    real log_z = log(t) - eta;
    if (log_z > log_double_max()) return -eta;
    if (aux > 500) return log_gamma_haz_large(t, eta, aux);
    real z = exp(log_z);
    if (z > aux + fmax(1, sqrt(aux)))
      return -log(t) - log_gamma_q_cf_factor(aux, z);
    return (aux - 1) * log_z - eta - z - lgamma(aux)
           - log_gamma_surv_from_log_x(aux, log_z);
  } else if (dist == 9) {
    real z = inv(sqrt(aux2)) * (log(t) - eta) / aux;
    real log_w = log(aux2) + z;
    if (log_w > log_double_max())
      return -log(aux) - log(t) + 0.5 * log(aux2) + z;
    if (aux2 > 500) return log_gengamma_haz_large(t, eta, aux, aux2);
    real w = exp(log_w);
    if (w > aux2 + fmax(1, sqrt(aux2)))
      return -log(aux) - log(t) - 0.5 * log(aux2)
             - log_gamma_q_cf_factor(aux2, w);
    return gengamma_lpdf(t | eta, aux, aux2)
           - log_gamma_surv_from_log_x(aux2, log_w);
  }
  else
    return log_haz_scalar(dist, t, eta, aux, aux2);
}

// Log density evaluated without forming log(h) + log(S). In deep tails those
// two terms can be +inf and -inf even when the density has the well-defined
// limiting value zero. This helper is shared by the event likelihood and the
// numerator of the marginal hazard.
//
// The time arrives as a base log time plus an offset, and the centered log
// time is formed as (log_t_base - eta) + offset. The quadrature below places
// its nodes at offsets far smaller than an ULP of the base: with bounds one
// ULP apart at 0.1 and eta = log(0.1), every node's log time is eta to the
// last bit, while the standardized endpoints at a scale of 1e-17 are -17 and
// -3. Adding the offset to the small centered difference keeps that.
real log_density_offset(int dist, real log_t_base, real shift, real eta,
                        real aux, real aux2) {
  real log_t = log_t_base + shift;
  real centered = (log_t_base - eta) + shift;
  if (dist <= 5) {
    real t = exp(log_t);
    real log_ch;
    if (dist == 1) log_ch = log_t + eta;
    else if (dist == 2) log_ch = aux * log_t + eta;
    else if (dist == 3)
      log_ch = eta - log(aux) + aux * t + log1m_exp(-aux * t);
    else if (dist == 4) log_ch = centered;
    else log_ch = aux * centered;
    if (log_ch > 700) return negative_infinity();
    return log_haz_scalar(dist, t, eta, aux, aux2) - exp(log_ch);
  } else if (dist == 6) {
    real z = centered / aux;
    return -0.5 * square(z) - log(aux) - log_t - 0.5 * log(2 * pi());
  } else if (dist == 7) {
    real z = aux * centered;
    if (z >= 0)
      return log(aux) - log_t - z - 2 * log1p_exp(-z);
    return log(aux) - log_t + z - 2 * log1p_exp(z);
  } else if (dist == 8) {
    real log_z = centered;
    if (log_z > 700) return negative_infinity();
    if (aux > 500) return log_gamma_density_large(aux, log_z, eta);
    return (aux - 1) * log_z - eta - exp(log_z) - lgamma(aux);
  } else {
    real Q = inv(sqrt(aux2));
    real z = Q * centered / aux;
    real log_w = log(aux2) + z;
    if (log_w > 700) return negative_infinity();
    if (aux2 > 500)
      return log_gengamma_density_large(log_t, centered / aux, aux, aux2);
    return -log(aux) - log_t - 0.5 * log(aux2) * (1 - 2 * aux2)
           + aux2 * z - exp(log_w) - lgamma(aux2);
  }
}

real log_density_scalar(int dist, real t, real eta, real aux, real aux2) {
  return log_density_offset(dist, log(t), 0, eta, aux, aux2);
}

real log1m_exp_neg_exp(real log_h) {
  if (log_h < -20) {
    real h = exp(log_h);
    return log_h + log1p(-0.5 * h + square(h) / 6);
  }
  if (log_h > 700) return 0;
  return log1m_exp(-exp(log_h));
}

// Log CDF evaluated directly in the tail where 1 - S rounds to zero.
real log_cdf_scalar(int dist, real t, real eta, real aux, real aux2) {
  if (dist == 1) {
    real log_h = log(t) + eta;
    return log1m_exp_neg_exp(log_h);
  } else if (dist == 2) {
    real log_h = aux * log(t) + eta;
    return log1m_exp_neg_exp(log_h);
  } else if (dist == 3) {
    real log_h = eta - log(aux) + aux * t + log1m_exp(-aux * t);
    return log1m_exp_neg_exp(log_h);
  } else if (dist == 4) {
    real log_h = log(t) - eta;
    return log1m_exp_neg_exp(log_h);
  } else if (dist == 5) {
    real log_h = aux * (log(t) - eta);
    return log1m_exp_neg_exp(log_h);
  } else if (dist == 6) {
    // std_normal_lcdf() is the well-conditioned member of Stan's normal tail
    // pair (see log_std_normal_surv above), and the log CDF is exactly what it
    // computes, so no reflection is needed here.
    return std_normal_lcdf((log(t) - eta) / aux);
  } else if (dist == 7) {
    return -log1p_exp(-aux * (log(t) - eta));
  } else if (dist == 8) {
    return log_gamma_cdf_from_log_x(aux, log(t) - eta);
  } else {
    if (aux2 > 500)
      return log_gengamma_tail_large((log(t) - eta) / aux, aux2, 0);
    real log_w = log(aux2) + inv(sqrt(aux2)) * (log(t) - eta) / aux;
    return log_gamma_cdf_from_log_x(aux2, log_w);
  }
}

// Log cumulative hazard, for the five families whose H(t) has a closed form
// that survives on the log scale. Only these are ever asked for: the sole
// caller, log_cumhaz_diff(), is itself reached only under `dist <= 5` in
// log_surv_increment(). The final branch is Weibull AFT (dist 5); a dist above
// 5 would be a programming error rather than a supported input, so it is
// rejected instead of silently returning a Weibull-AFT value.
real log_cumhaz_scalar(int dist, real t, real eta, real aux) {
  if (dist == 1) return log(t) + eta;
  if (dist == 2) return aux * log(t) + eta;
  if (dist == 3)
    return eta - log(aux) + aux * t + log1m_exp(-aux * t);
  if (dist == 4) return log(t) - eta;
  if (dist == 5) return aux * (log(t) - eta);
  reject("log_cumhaz_scalar() has no closed form for dist = ", dist);
  // Unreachable: reject() throws. Present because a non-void Stan function
  // must end in a return to satisfy the compiler's return guarantee, which
  // older stanc versions do not infer from a trailing reject().
  return not_a_number();
}

// log(exp(z) - 1) where the argument arrives as log(z), which is how the
// Gompertz and Weibull cumulative-hazard differences below reach it.
real log_expm1_from_log_x(real log_x) {
  if (log_x < -10) {
    real x = exp(log_x);
    return log_x + log1p(0.5 * x + square(x) / 6);
  }
  // The overflow is in expm1(z), which leaves double precision at z near 709,
  // so the guard belongs on z = exp(log_x) rather than on log_x itself. Tested
  // against log_x, it fired only above exp(700), and every log_x between
  // log(709) and 700 returned log(inf) = inf: for a Gompertz fit with delayed
  // entry or interval censoring that made the log-likelihood -inf and the draw
  // was rejected, at parameter values where the true log difference is an
  // ordinary finite number. Above the threshold log(e^z - 1) is z to well
  // under double precision.
  if (log_x > log(700)) return exp(log_x);
  return log(expm1(exp(log_x)));
}

// log(t_upper / t_lower) without cancellation for close bounds and without
// overflow for a lower bound near the bottom of the double range. log1p of
// the relative gap is exact for close bounds, and the quotient it takes
// overflows to +inf once t_lower is a subnormal, where the difference of the
// two logs has no cancellation left to fear.
real log_time_ratio(real t_upper, real t_lower) {
  if (t_lower < t_upper * 1e-8) return log(t_upper) - log(t_lower);
  return log1p((t_upper - t_lower) / t_lower);
}

// log(1 - exp(-a b)) for positive a and b whose product can underflow to
// zero: a Gompertz shape of 1e-310 times an interval of 1e-14, say. There the
// value is log(a) + log(b) to within a relative a b / 2, which is the same
// number the log-scale route took before the difference was rewritten.
real log1m_exp_neg_prod(real a, real b) {
  real ab = a * b;
  if (ab == 0) return log(a) + log(b);
  return log1m_exp(-ab);
}

// log(H(u) - H(l)). The Weibull and Gompertz differences are written from
// the UPPER bound, as a log H(u) + log(1 - exp(-(a log(u / l)))), rather
// than from the lower bound as a log t_l + log(expm1(a log(u / l))). The two
// are the same number, but with a shape of 3e14, l = 0.5 and u a hair under
// 1 the lower form adds -2e14 to +2e14 and keeps rounding of order 0.05 in
// a value near -2.3, while the upper form's first term is that small value
// itself and its second is zero. Where a log(u / l) is small the two forms
// agree to rounding, so nothing is lost on narrow intervals.
real log_cumhaz_diff(int dist, real t_upper, real t_lower, real eta,
                     real aux) {
  real dt = t_upper - t_lower;
  if (dt == 0) return negative_infinity();
  if (dist == 1) return eta + log(dt);
  if (dist == 4) return -eta + log(dt);
  if (dist == 3)
    return eta - log(aux) + aux * t_upper + log1m_exp_neg_prod(aux, dt);
  if (t_lower == 0) return log_cumhaz_scalar(dist, t_upper, eta, aux);
  {
    real log_tail = log1m_exp_neg_prod(aux, log_time_ratio(t_upper,
                                                           t_lower));
    if (dist == 2) return eta + aux * log(t_upper) + log_tail;
    // Weibull AFT: the shape multiplies log(t_upper) - eta as one small
    // difference. As aux * log(t_upper) - aux * eta the two products are
    // each 1e16 at a shape of 1e17 with the bound near exp(eta), and their
    // rounding swallowed a difference of -1.39.
    return aux * (log(t_upper) - eta) + log_tail;
  }
}

// log S(upper) - log S(lower), with a cumulative-hazard difference for the
// five exponential/Weibull/Gompertz families.
real log_surv_increment(int dist, real t_upper, real t_lower, real eta,
                        real aux, real aux2) {
  if (dist <= 5)
    return neg_exp_cumhaz(log_cumhaz_diff(dist, t_upper, t_lower, eta, aux));
  if (t_lower == 0)
    return log_surv_scalar(dist, t_upper, eta, aux, aux2);
  {
    real log_ratio = log_time_ratio(t_upper, t_lower);
    if (dist == 6) {
      real z_lower = (log(t_lower) - eta) / aux;
      real dz = log_ratio / aux;
      real z_upper = z_lower + dz;
      if (z_lower > 5) {
        return -0.5 * dz * (z_upper + z_lower)
               - (log_std_normal_hazard(z_upper)
                  - log_std_normal_hazard(z_lower));
      }
    } else if (dist == 7) {
      real z_lower = aux * (log(t_lower) - eta);
      if (z_lower > 0) {
        real dz = aux * log_ratio;
        real z_upper = z_lower + dz;
        return -dz - (log1p_exp(-z_upper) - log1p_exp(-z_lower));
      }
    } else {
      real shape = dist == 8 ? aux : aux2;
      real log_x_lower;
      real dlog_x;
      if (dist == 8) {
        log_x_lower = log(t_lower) - eta;
        dlog_x = log_ratio;
      } else {
        real Q = inv(sqrt(aux2));
        log_x_lower = log(aux2) + Q * (log(t_lower) - eta) / aux;
        dlog_x = Q * log_ratio / aux;
      }
      // Above a shape of 500 the continued fraction is used only beyond
      // 1.2 shape, as in log_gamma_tail_large().
      if (log_x_lower > (shape > 500 ? log(1.2 * shape)
                                     : log(shape + fmax(1, sqrt(shape))))) {
        // `log(expm1(dlog_x))` is formed BEFORE the guard below, so the
        // guard cannot protect it: a generalized gamma with sigma 0.0009
        // over (1, 2] has dlog_x = log(2) / 0.0009, about 770, where
        // expm1() leaves the double range. The value survives, since
        // log(inf) is inf and the guard then returns -inf, but the reverse
        // sweep does not: d log(y) / dy at y = inf is 0 and d expm1(z) / dz
        // at z = 770 is inf, and their product is NaN. CmdStan rejects the
        // initial value of `surv_ll_status(9, 2, 1, 0, 3, -0.009, 0.0009,
        // 1)` for a non-finite gradient at a finite log density. The helper
        // is the same function without the intermediate, returning z itself
        // above exp(700), where log(e^z - 1) is z to well under double
        // precision.
        real log_dx = log_x_lower + log_expm1_from_log_x(log(dlog_x));
        // The increment of the incomplete-gamma argument can overflow: a
        // generalized gamma with sigma 0.0009 over (1, 2] has an upper
        // argument of exp(780). The survival ratio is then zero to double
        // precision and the increment -inf, which the caller reads as an
        // interval holding everything that remains; the continued-fraction
        // factor at an infinite argument gave NaN instead, and the interval
        // fell to a quadrature whose grid cannot see the layer holding its
        // mass. The decision is on the increment, never on the endpoints:
        // a Gamma of shape 1 at eta = -710 has both cumulative hazards
        // beyond the double range at entry 1 and one ULP above it, and
        // their difference, exp(710) * 2^-52, is a finite log likelihood
        // near -4.96e292 that an endpoint test threw away as -inf.
        if (log_dx > log_double_max())
          return negative_infinity();
        real dx = exp(log_dx);
        // An overflowing upper argument with a finite increment means the
        // increment itself is near the top of the double range. The tail
        // form below drops the continued-fraction factors' ratio, which is
        // exp(-dlog_x) times 1 + O(shape / x_lower), and that O() term is
        // at most shape / x_lower in the log against a value near -1e308:
        // nothing a double can see, whatever x_lower is.
        real log_x_upper = log_x_lower + dlog_x;
        if (log_x_upper > log_double_max())
          return -dx + (shape - 1) * dlog_x;
        {
          real x_lower = exp(log_x_lower);
          real x_upper = exp(log_x_upper);
          return -dx + shape * dlog_x
                 + log_gamma_q_cf_factor(shape, x_upper)
                 - log_gamma_q_cf_factor(shape, x_lower);
        }
      }
    }
  }
  return log_surv_scalar(dist, t_upper, eta, aux, aux2)
         - log_surv_scalar(dist, t_lower, eta, aux, aux2);
}

// Whether log_surv_increment() takes one of its tail branches for these
// inputs, where the increment is formed without differencing two survival
// logs and carries only rounding relative to itself. Mirrors the branch
// conditions above; the closed-form families always do, and the log-logistic
// never reaches here because its interval has its own closed form.
int surv_increment_is_analytic(int dist, real t_lower, real eta, real aux,
                               real aux2) {
  if (dist <= 5) return 1;
  if (t_lower == 0) return 1;
  if (dist == 6) return (log(t_lower) - eta) / aux > 5;
  if (dist == 7) return aux * (log(t_lower) - eta) > 0;
  {
    real shape = dist == 8 ? aux : aux2;
    real log_x_lower = dist == 8
                         ? log(t_lower) - eta
                         : log(aux2) + inv(sqrt(aux2)) * (log(t_lower) - eta)
                                       / aux;
    return log_x_lower > (shape > 500 ? log(1.2 * shape)
                                      : log(shape + fmax(1, sqrt(shape))));
  }
}

// Composite Simpson on the offset range [a, b] from the base log time s_l,
// on the integrand f(e^s) e^s accumulated with log_sum_exp, doubling the
// panel count until two successive estimates agree to 1e-9 in the log,
// which puts the finer one within a few 1e-11 of the value, since the
// difference of two Simpson estimates overstates the finer one's error
// about sixteenfold. Every node is s_l plus an offset, and the offset travels separately
// into the density: a node formed as exp(s_l + offset) and logged again
// loses any offset below an ULP of s_l, which is every node of a narrow
// interval. Returns NaN when eleven doublings do not converge.
real log_simpson_offsets(int dist, real s_l, real a, real b, real eta,
                         real aux, real aux2) {
  real width = b - a;
  real f_a = log_density_offset(dist, s_l, a, eta, aux, aux2) + s_l + a;
  real f_b = log_density_offset(dist, s_l, b, eta, aux, aux2) + s_l + b;
  int n = 8;
  real prev = not_a_number();
  real cur = negative_infinity();
  if (width <= 0) return negative_infinity();
  for (level in 1:11) {
    real h = width / n;
    vector[n + 1] terms;
    terms[1] = f_a;
    terms[n + 1] = f_b;
    for (i in 1:(n - 1)) {
      real shift = a + i * h;
      real w = (i % 2 == 1) ? log(4.0) : log(2.0);
      terms[i + 1] = log_density_offset(dist, s_l, shift, eta, aux, aux2)
                     + s_l + shift + w;
    }
    cur = log_sum_exp(terms) + log(h) - log(3.0);
    if (!is_nan(prev) && abs(cur - prev) < 1e-9) return cur;
    prev = cur;
    n = 2 * n;
  }
  return not_a_number();
}

// Log P(t_lower < T <= t_upper) by quadrature of the density, for an interval
// that neither difference resolves. A single Simpson pass over the whole
// interval serves when it converges. When the mass sits in a layer next to
// one endpoint far narrower than any grid, it does not, and the interval is
// then cut geometrically toward the heavier endpoint: piece j covers the
// distances from that endpoint between width / 2^(j + 1) and width / 2^j,
// so a layer of any scale down to width / 2^60 falls inside a piece where
// the integrand varies by a bounded factor, and the innermost sliver, where
// the density is constant to rounding, is its value times its length. A
// piece that still does not converge is dropped only when its upper bound,
// the larger endpoint value times its length, is below the total so far by
// 25 in the log, under 1.4e-11 of it; otherwise the value is unknown and
// NaN is returned, which the likelihood treats as a rejection rather than
// a number. Returning the last unconverged estimate put a generalized-gamma
// interval 8 log units high, a factor of 2700 in the likelihood.
real log_interval_prob_quad(int dist, real t_upper, real t_lower, real eta,
                            real aux, real aux2) {
  real s_l = log(t_lower);
  real width = log_time_ratio(t_upper, t_lower);
  real whole;
  real f_l;
  real f_u;
  real total = negative_infinity();
  int from_upper;
  if (t_upper <= t_lower) return negative_infinity();
  whole = log_simpson_offsets(dist, s_l, 0, width, eta, aux, aux2);
  if (!is_nan(whole)) return whole;
  f_l = log_density_offset(dist, s_l, 0, eta, aux, aux2) + s_l;
  f_u = log_density_offset(dist, s_l, width, eta, aux, aux2) + s_l + width;
  from_upper = f_u > f_l;
  // Innermost first, so the pieces that hold the mass are summed before
  // the far ones are judged against the total.
  {
    real sliver = width / 2^60;
    real edge = from_upper ? width - sliver : 0;
    total = log_density_offset(dist, s_l, edge, eta, aux, aux2) + s_l + edge
            + log(sliver);
  }
  for (k in 0:59) {
    int j = 59 - k;
    real far = width / 2^j;
    real near = far / 2;
    real a = from_upper ? width - far : near;
    real b = from_upper ? width - near : far;
    real piece = log_simpson_offsets(dist, s_l, a, b, eta, aux, aux2);
    if (is_nan(piece)) {
      // Unconverged, but bounded above by the larger endpoint value times
      // the length; negligible beside what is already summed means it does
      // not matter, and anything else means the answer is not known.
      real bound = fmax(log_density_offset(dist, s_l, a, eta, aux, aux2) + s_l
                        + a,
                        log_density_offset(dist, s_l, b, eta, aux, aux2) + s_l
                        + b) + log(b - a);
      if (bound < total - 25) continue;
      return not_a_number();
    }
    total = log_sum_exp(total, piece);
  }
  return total;
}

// log P(l < T <= u | T > e) for the log-logistic, in a closed form with no
// subtraction of nearby numbers. With z = a (log t - eta), F = 1 / (1 +
// e^{-z}), S = 1 / (1 + e^{z}) and g = log1p_exp,
//   log(F(u) - F(l)) = z_l + log(expm1(d)) - g(z_l) - g(z_u)
// for d = a log(u / l) and z_u = z_l + d. Written that way the terms in
// z_u and d cancel each other, and with a shape of 1e17 they are each near
// 7e16 while the answer is log(1/2): rounding in either swamped it. Using
// log(expm1(d)) = d + log1m_exp(-d) and g(z_u) = z_u + log1p_exp(-z_u), the
// large parts cancel algebraically and what is left is
//   log1m_exp(-d) - log1p_exp(-z_u) - g(z_l),
// every term of which is bounded by the size of the answer. Conditioning
// adds g(z_e), and g(z_e) - g(z_l) is taken by the signs of the two, with
// g(z) = max(z, 0) + log1p(e^{-|z|}): both negative gives a difference of
// two small log1p terms, both positive gives (z_e - z_l), the log of a time
// ratio, plus two small terms, and a straddle gives -z_l plus small terms.
// Two enormous g values are never differenced: with eta = -1e16 the sum of
// an unconditional log probability and -log S(e) returned 0 for a value of
// -0.46, and with a shape of 1e17 and both z far negative it returned 32
// for a value of 0. Unconditional is e = 0, where g(z_e) is 0.
real log_loglogistic_interval(real t_upper, real t_lower, real t_entry,
                              real eta, real aux) {
  // The lower and upper centered log times each have two forms, and each
  // fails somewhere. Formed from the previous point plus a log time ratio,
  // (log e - eta) + log(l / e) say, a centered log time keeps an offset
  // below an ULP of the log, but when the points straddle the center at a
  // large shape the two terms cancel, each near 0.7 for bounds 0.5 and a
  // hair under 1, and the shape turns the rounding into units. Formed
  // directly as log t - eta it is exact there, one small difference, but
  // two points an ULP apart have the same rounded log and the offset is
  // gone. The form is chosen by which point sits nearer the center: when
  // the later point is nearer, its own difference is the smaller and the
  // more accurate, and otherwise the two terms of the sum share a sign and
  // nothing cancels. Two points that straddle the center take the direct
  // form whatever their distances: at equal distances the sum is two
  // opposite terms that cancel to rounding. A difference of two scores is
  // then taken from the ratio it was built from, never from the two rounded
  // scores.
  real centered_e = t_entry > 0 ? log(t_entry) - eta : negative_infinity();
  real centered_l = log(t_lower) - eta;
  int lower_from_entry = 0;
  real lower_ratio = 0;
  real log_ratio = log_time_ratio(t_upper, t_lower);
  real centered_direct = log(t_upper) - eta;
  real centered_u;
  real z_l;
  real z_u;
  real lp;
  if (t_entry > 0 && t_entry != t_lower && centered_l * centered_e >= 0
      && !(abs(centered_l) < abs(centered_e))) {
    lower_ratio = log_time_ratio(t_lower, t_entry);
    centered_l = centered_e + lower_ratio;
    lower_from_entry = 1;
  } else if (t_entry == t_lower) {
    centered_l = centered_e;
    lower_from_entry = 1;
  }
  centered_u = centered_direct * centered_l < 0
                 || abs(centered_direct) < abs(centered_l)
                 ? centered_direct
                 : centered_l + log_ratio;
  z_l = aux * centered_l;
  z_u = aux * centered_u;
  lp = log1m_exp_neg_prod(aux, log_ratio) - log1p_exp(-z_u);
  if (t_entry > 0) {
    real z_e = aux * centered_e;
    if (z_e >= 0) {
      real drop = lower_from_entry
                    ? -aux * lower_ratio
                    : aux * (centered_e - centered_l);
      return lp + drop + log1p(exp(-z_e)) - log1p(exp(-z_l));
    }
    if (z_l >= 0) return lp + log1p(exp(z_e)) - z_l - log1p(exp(-z_l));
    return lp + log1p(exp(z_e)) - log1p(exp(z_l));
  }
  return lp - log1p_exp(z_l);
}

// Whether a CDF difference resolves the interval. The result is
//   log F(u) + log(1 - exp(log F(l) - log F(u))),
// and the two log CDFs each carry rounding near eps * |log F(u)|. The first
// term carries that rounding whatever route is taken; it is the rounding of
// the answer itself. The second term is where a difference goes wrong: an
// error e in the exponent moves it by e (1 - m) / m, with m the interval's
// mass as a fraction of F(u). So the cancellation error is
//   eps * |log F(u)| * (1 - m) / m,
// and the difference is trusted when that is below 1e-11, which is m above
// 1e-5 * max(1, |log F(u)|), OR when (1 - m) / m is at most one, which is m
// of at least one half: the cancellation then adds no more than the answer's
// own rounding, however deep the tail. That second clause is what keeps a
// wide lower-tail interval on the difference. With a log-normal at sigma
// 1e-4 and eta = log(2) + 1, the interval (1, 2] has log F(2) near -5e7 and
// F(1) negligible beside it; the answer is log F(2) to eleven digits, while
// the density's mass sits in a layer next to the upper bound far narrower
// than any grid, and the quadrature came back 9.3 log units high.
int cdf_diff_resolves(real log_cdf_upper, real log_cdf_lower) {
  real mass;
  if (log_cdf_upper <= log_cdf_lower) return 0;
  mass = -expm1(log_cdf_lower - log_cdf_upper);
  return mass >= 0.5 || mass > 1e-5 * fmax(1, -log_cdf_upper);
}

// The same test for the survival increment log S(u) - log S(l). Formed by
// differencing two survival logs its error is near eps * |log S(l)| and the
// same two clauses apply. Formed in a tail branch it carries only rounding
// relative to itself, so any negative value resolves the interval, negative
// infinity included: that is an interval holding everything past S(l), for
// which log1m_exp() is exactly zero. A log-normal with sigma 5e-8 at t = 1
// has log S near -1.25e15 and an increment of -0.22 over one ULP, an
// interval holding a fifth of what remains; the quadrature cannot resolve
// the layer that mass sits in, and its result cancelled against
// log S(entry) to the wrong conditional value.
int surv_increment_resolves(real increment, real log_surv_lower,
                            int analytic) {
  real mass;
  if (is_nan(increment) || increment >= 0) return 0;
  // A -inf increment with a finite log S(l) is S(u) underflowing to zero
  // beside a representable S(l): the interval holds all of what remains to
  // within less than an ULP of it, whichever way the increment was formed.
  // Both survivals underflowing gives NaN above, not -inf.
  if (analytic || is_inf(increment)) return 1;
  mass = -expm1(increment);
  return mass >= 0.5 || mass > 1e-5 * fmax(1, -log_surv_lower);
}

// Log P(t_lower < T <= t_upper). The route is chosen by what resolves the
// interval, not by which one returns a finite number:
//
// * The five exponential/Weibull/Gompertz families have a closed-form
//   cumulative hazard whose difference is computed analytically, so
//   log S(l) + log(1 - exp(-dH)) is exact to rounding wherever the bounds
//   themselves are representable, and no other route is ever needed.
// * The log-logistic has the closed form above.
// * The log-normal, gamma and generalized gamma take the CDF difference in the
//   lower half and the survival increment in the upper half, each only when
//   the resolution test says its rounding is well below the mass, and fall
//   back to quadrature of the density otherwise.
real log_interval_prob_scalar(int dist, real t_upper, real t_lower, real eta,
                              real aux, real aux2) {
  if (t_upper <= t_lower) return negative_infinity();
  if (t_lower == 0) return log_cdf_scalar(dist, t_upper, eta, aux, aux2);
  if (dist <= 5)
    return log_surv_scalar(dist, t_lower, eta, aux, aux2)
           + log1m_exp_neg_exp(log_cumhaz_diff(dist, t_upper, t_lower, eta,
                                               aux));
  if (dist == 7)
    return log_loglogistic_interval(t_upper, t_lower, 0, eta, aux);
  {
    real log_cdf_upper = log_cdf_scalar(dist, t_upper, eta, aux, aux2);
    if (log_cdf_upper < -0.6931471805599453) {
      real log_cdf_lower = log_cdf_scalar(dist, t_lower, eta, aux, aux2);
      if (cdf_diff_resolves(log_cdf_upper, log_cdf_lower))
        return log_diff_exp(log_cdf_upper, log_cdf_lower);
    } else {
      real log_surv_lower = log_surv_scalar(dist, t_lower, eta, aux, aux2);
      real inc = log_surv_increment(dist, t_upper, t_lower, eta, aux, aux2);
      if (surv_increment_resolves(inc, log_surv_lower,
                                  surv_increment_is_analytic(dist, t_lower,
                                                             eta, aux, aux2)))
        return log_surv_lower + log1m_exp(inc);
    }
  }
  return log_interval_prob_quad(dist, t_upper, t_lower, eta, aux, aux2);
}

// Log P(t_lower < T <= t_upper | T > t_entry), for delayed entry. Left
// censoring passes t_lower == t_entry.
//
// The same routing as log_interval_prob_scalar(), conditioned on entry. For
// the closed-form families both factors, log S(l)/S(entry) = -dH(entry, l)
// and log(1 - S(u)/S(l)) = log(1 - exp(-dH(l, u))), come from analytic
// cumulative-hazard differences and are exact to rounding. For the others the
// CDF difference over S(entry) is the lower-tail form: F(u) < 1/2 forces
// S(entry) > 1/2, so log S(entry) is a small negative number and cannot
// reintroduce the huge right-tail terms the increment form exists to avoid.
// Gamma with shape 10 puts S at exactly 1.0 in double precision at t = 0.025,
// 0.05 and 0.1 alike, so every survival increment there is zero and only the
// CDF route has the value, which is -38.22216 for the interval (0.05, 0.1]
// with entry at 0.025. When neither difference resolves the interval, the
// quadrature does, and S(entry) is divided out afterward.
real log_cond_interval_prob(int dist, real t_upper, real t_lower, real t_entry,
                            real eta, real aux, real aux2) {
  if (t_upper <= t_lower) return negative_infinity();
  if (dist <= 5) {
    real log_reach = t_lower == t_entry
                       ? 0
                       : neg_exp_cumhaz(log_cumhaz_diff(dist, t_lower,
                                                        t_entry, eta, aux));
    return log_reach
           + log1m_exp_neg_exp(log_cumhaz_diff(dist, t_upper, t_lower, eta,
                                               aux));
  }
  if (dist == 7)
    return log_loglogistic_interval(t_upper, t_lower, t_entry, eta, aux);
  {
    real log_cdf_upper = log_cdf_scalar(dist, t_upper, eta, aux, aux2);
    if (log_cdf_upper < -0.6931471805599453) {
      real log_cdf_lower = log_cdf_scalar(dist, t_lower, eta, aux, aux2);
      if (cdf_diff_resolves(log_cdf_upper, log_cdf_lower))
        return log_diff_exp(log_cdf_upper, log_cdf_lower)
               - log_surv_scalar(dist, t_entry, eta, aux, aux2);
    } else {
      real log_surv_lower = log_surv_scalar(dist, t_lower, eta, aux, aux2);
      real inc = log_surv_increment(dist, t_upper, t_lower, eta, aux, aux2);
      if (surv_increment_resolves(inc, log_surv_lower,
                                  surv_increment_is_analytic(dist, t_lower,
                                                             eta, aux, aux2)))
        return (t_lower == t_entry
                  ? 0
                  : log_surv_increment(dist, t_lower, t_entry, eta, aux, aux2))
               + log1m_exp(inc);
    }
  }
  return log_interval_prob_quad(dist, t_upper, t_lower, eta, aux, aux2)
         - log_surv_scalar(dist, t_entry, eta, aux, aux2);
}

// Status-aware single-observation log-likelihood with optional delayed entry.
real surv_ll_status(int dist, real time, real start_time, real delay_time,
                    int status, real eta, real aux, real aux2) {
  real l;
  if (status == 0) {            // right-censored: log S(t)
    if (delay_time > 0)
      l = log_surv_increment(dist, time, delay_time, eta, aux, aux2);
    else
      l = log_surv_scalar(dist, time, eta, aux, aux2);
  } else if (status == 1) {     // event: log h(t) + log S(t)  (or log f(t))
    if (delay_time > 0)
      l = log_haz_full(dist, time, eta, aux, aux2)
          + log_surv_increment(dist, time, delay_time, eta, aux, aux2);
    else
      l = log_density_scalar(dist, time, eta, aux, aux2);
  } else if (status == 2) {     // left-censored: event in (entry, t]
    // Under delayed entry this is the conditional probability of an event in
    // (delay, t]. With delay = 0 this reduces to log F(t).
    if (delay_time > 0)
      l = log_cond_interval_prob(dist, time, delay_time, delay_time, eta, aux,
                                 aux2);
    else
      l = log_cdf_scalar(dist, time, eta, aux, aux2);
  } else {                       // interval-censored: log(S(lower) - S(upper))
    // Under delayed entry the quantity is conditional on survival to entry,
    // P(lower < T <= upper | T > entry). Forming the unconditional interval
    // probability and then subtracting log S(entry) is that quantity
    // algebraically, but both terms grow without bound in the tail, so the
    // subtraction cancels away the significant digits and gives -Inf - -Inf,
    // i.e. NaN, once either underflows. Build it from increments instead:
    // log S(lower)/S(entry) + log[1 - S(upper)/S(lower)]. Each factor is a
    // conditional probability computed directly, and `log_surv_increment()`
    // already computes exactly these ratios stably. The three other status
    // branches above take that route for the same reason; this one did not.
    //
    // That form is right in the right tail and wrong in the left one, where
    // survival rounds to one and every increment collapses to zero.
    // `log_cond_interval_prob()` picks whichever of the two is representable.
    if (delay_time > 0)
      l = log_cond_interval_prob(dist, time, start_time, delay_time, eta, aux,
                                 aux2);
    else
      l = log_interval_prob_scalar(dist, time, start_time, eta, aux, aux2);
  }
  return l;
}


// Population-standardized (marginal) survival at time t: mean over a set of
// linear predictors of S(t | eta_i). This is S-bar(t) = E_x[S(t|x)].
real mean_surv(int dist, real t, vector eta, real aux, real aux2) {
  int n = num_elements(eta);
  vector[n] s;
  for (i in 1:n) s[i] = exp(log_surv_scalar(dist, t, eta[i], aux, aux2));
  return mean(s);
}

// Log of the mean of survivals given by their logs, unweighted and with log
// weights that sum to one. Near a mean of one the log-sum-exp form loses the
// cumulative hazard: a log survival of -1e-20 added to a log count or weight
// is rounded away. There the mean of expm1() of the logs, minus the mean
// failure probability, keeps it. Past -0.5 the log-sum-exp form is the
// accurate one, and it stays finite where the mean underflows.
real log_mean_prob(vector log_s) {
  real d = mean(expm1(log_s));
  if (d > -0.5) return log1p(d);
  return log_sum_exp(log_s) - log(num_elements(log_s));
}
real log_wmean_prob(vector log_s, vector log_w) {
  real d = dot_product(exp(log_w), expm1(log_s));
  if (d > -0.5) return log1p(d);
  return log_sum_exp(log_w + log_s);
}

// Population-standardized (marginal) log survival at time t, in log space:
//   log S-bar(t) = log_sum_exp_i(log S(t|eta_i)) - log(n).
// Stays finite where the natural-scale mean(S) underflows to 0 deep in the tail,
// so the marginal cumulative hazard (cumhaz = -log S-bar) does not blow up to
// +inf at extreme prediction times (the same log-space form as log_mean_haz).
real log_mean_surv(int dist, real t, vector eta, real aux, real aux2) {
  int n = num_elements(eta);
  vector[n] log_s;
  for (i in 1:n) log_s[i] = log_surv_scalar(dist, t, eta[i], aux, aux2);
  return log_mean_prob(log_s);
}

// Population-standardized (marginal) log hazard at time t:
//   log h-bar(t) = log E_x[f(t|x)] - log E_x[S(t|x)]   (= log of -d/dt log S-bar).
// Stays on the log scale (log_sum_exp of numerator and denominator), so the
// marginal log hazard ratio (predict type "loghr") is finite even where the
// natural-scale hazard underflows to 0 deep in the tail.
real log_mean_haz(int dist, real t, vector eta, real aux, real aux2) {
  int n = num_elements(eta);
  vector[n] log_s;
  vector[n] log_num;
  real max_log_s;
  for (i in 1:n) {
    log_s[i] = log_surv_scalar(dist, t, eta[i], aux, aux2);
  }
  max_log_s = max(log_s);
  if (is_inf(max_log_s)) {
    int best = 1;
    for (i in 2:n) {
      if ((dist <= 3 && eta[i] < eta[best])
          || (dist >= 4 && eta[i] > eta[best])) best = i;
    }
    return log_haz_full(dist, t, eta[best], aux, aux2);
  }
  for (i in 1:n) {
    log_s[i] -= max_log_s;
    log_num[i] = log_haz_full(dist, t, eta[i], aux, aux2) + log_s[i];
    if (is_nan(log_num[i]))
      log_num[i] = log_density_scalar(dist, t, eta[i], aux, aux2)
                   - max_log_s;
  }
  return log_sum_exp(log_num) - log_sum_exp(log_s);
}

// Restricted mean survival time over [grid[1], grid[g]] by the trapezoidal
// rule on the standardized survival curve. `grid` should start at 0.
real rmst_param(int dist, vector grid, vector eta, real aux, real aux2) {
  int g = num_elements(grid);
  vector[g] sbar;
  real area = 0;
  for (p in 1:g) sbar[p] = mean_surv(dist, grid[p], eta, aux, aux2);
  for (p in 2:g) area += 0.5 * (grid[p] - grid[p - 1]) * (sbar[p] + sbar[p - 1]);
  return area;
}
