#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <math.h>

/* Column-major index for an nrow x ncol R matrix (64-bit safe) */
#define MAT(x, r, c, nrow) ((x)[(R_xlen_t)(r) + (R_xlen_t)(c) * (R_xlen_t)(nrow)])
/* 3D column-major index for a k x k x nr array (64-bit safe) */
#define ARR3(x, r, c, t, k) ((x)[(R_xlen_t)(r) + (R_xlen_t)(c) * (R_xlen_t)(k) + (R_xlen_t)(t) * (R_xlen_t)(k) * (R_xlen_t)(k)])

/*
 * Log-space Hamilton filter with configurable initial state probabilities
 * and full t = 0 .. nr-1 likelihood accumulation.
 */
SEXP hamilton_filter_c(SEXP log_lik_sexp, SEXP P_sexp, SEXP init_prob_sexp) {
  if (!isReal(log_lik_sexp) || !isMatrix(log_lik_sexp)) {
    error("`log_lik` must be a numeric matrix.");
  }
  const int nr = nrows(log_lik_sexp);
  const int k = ncols(log_lik_sexp);
  if (nr < 1 || k < 1) {
    error("`log_lik` must have at least 1 row and 1 column.");
  }
  if (!isReal(P_sexp) || !isMatrix(P_sexp) || nrows(P_sexp) != k || ncols(P_sexp) != k) {
    error("`P` must be a k x k numeric matrix.");
  }
  if (!isReal(init_prob_sexp) || xlength(init_prob_sexp) != (R_xlen_t)k) {
    error("`init_prob` must be a numeric vector of length k.");
  }

  const double *log_lik = REAL(log_lik_sexp);
  const double *P = REAL(P_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  SEXP filt_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP pred_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP log_ft_sexp = PROTECT(allocVector(REALSXP, nr));
  double *lw = (double *)R_alloc((size_t)k, sizeof(double));
  double *filt = REAL(filt_sexp);
  double *pred = REAL(pred_sexp);
  double *log_ft_vec = REAL(log_ft_sexp);

  double ll = 0.0;
  const double eps_prob = 1e-300;
  int failed = 0;

  for (int t = 0; t < nr; ++t) {
    int is_missing = 0;
    int has_nan = 0;
    for (int j = 0; j < k; ++j) {
      const double v = MAT(log_lik, t, j, nr);
      if (ISNA(v)) {
        is_missing = 1;
        break;
      }
      if (ISNAN(v)) {
        has_nan = 1;
      }
    }

    double max_lw = R_NegInf;
    double pred_sum = 0.0;

    for (int j = 0; j < k; ++j) {
      double p_pred = 0.0;
      if (t == 0) {
        p_pred = init_prob[j];
      } else {
        for (int i = 0; i < k; ++i) {
          p_pred += MAT(P, j, i, k) * MAT(filt, t - 1, i, nr);
        }
      }
      if (ISNAN(p_pred)) {
        has_nan = 1;
        p_pred = eps_prob;
      } else if (p_pred < eps_prob) {
        p_pred = eps_prob;
      }
      MAT(pred, t, j, nr) = p_pred;
      pred_sum += p_pred;
      if (!is_missing && !has_nan) {
        lw[j] = log(p_pred) + MAT(log_lik, t, j, nr);
        if (ISNAN(lw[j])) {
          has_nan = 1;
        } else if (lw[j] > max_lw) {
          max_lw = lw[j];
        }
      }
    }

    if (is_missing && !has_nan) {
      log_ft_vec[t] = 0.0;
      for (int j = 0; j < k; ++j) {
        MAT(filt, t, j, nr) = MAT(pred, t, j, nr) / pred_sum;
      }
      continue;
    }

    if (has_nan || !R_FINITE(max_lw)) {
      ll = -(double)nr * 100.0;
      failed = 1;
      for (int tt = t; tt < nr; ++tt) {
        log_ft_vec[tt] = -100.0;
        for (int j = 0; j < k; ++j) {
          MAT(filt, tt, j, nr) = 1.0 / (double)k;
          if (tt > t || has_nan) {
            MAT(pred, tt, j, nr) = 1.0 / (double)k;
          }
        }
      }
      break;
    }

    double sum_exp = 0.0;
    for (int j = 0; j < k; ++j) {
      sum_exp += exp(lw[j] - max_lw);
    }

    const double log_ft = max_lw + log(sum_exp);
    log_ft_vec[t] = log_ft;
    ll += log_ft;

    for (int j = 0; j < k; ++j) {
      MAT(filt, t, j, nr) = exp(lw[j] - log_ft);
    }
  }

  if (!failed && !R_FINITE(ll)) {
    ll = -(double)nr * 100.0;
  }

  SEXP ll_sexp = PROTECT(ScalarReal(ll));
  SEXP out = PROTECT(allocVector(VECSXP, 4));
  SET_VECTOR_ELT(out, 0, ll_sexp);
  SET_VECTOR_ELT(out, 1, filt_sexp);
  SET_VECTOR_ELT(out, 2, pred_sexp);
  SET_VECTOR_ELT(out, 3, log_ft_sexp);

  SEXP nms = PROTECT(allocVector(STRSXP, 4));
  SET_STRING_ELT(nms, 0, mkChar("ll"));
  SET_STRING_ELT(nms, 1, mkChar("filt_prob"));
  SET_STRING_ELT(nms, 2, mkChar("pred_prob"));
  SET_STRING_ELT(nms, 3, mkChar("log_ft"));
  setAttrib(out, R_NamesSymbol, nms);

  UNPROTECT(6);
  return out;
}

/*
 * Log-space Hamilton filter for Time-Varying Transition Probabilities (TVTP).
 * P_arr is a k x k x nr array where P_arr[j, i, t] = P(S_t = j | S_{t-1} = i).
 */
SEXP hamilton_filter_tvtp_c(SEXP log_lik_sexp, SEXP P_arr_sexp, SEXP init_prob_sexp) {
  if (!isReal(log_lik_sexp) || !isMatrix(log_lik_sexp)) {
    error("`log_lik` must be a numeric matrix.");
  }
  const int nr = nrows(log_lik_sexp);
  const int k = ncols(log_lik_sexp);
  if (nr < 1 || k < 1) {
    error("`log_lik` must have at least 1 row and 1 column.");
  }
  const R_xlen_t expected_p_len = (R_xlen_t)k * (R_xlen_t)k * (R_xlen_t)nr;
  if (!isReal(P_arr_sexp) || xlength(P_arr_sexp) != expected_p_len) {
    error("`P_arr` must be a numeric array of dimension k x k x nr.");
  }
  if (!isReal(init_prob_sexp) || xlength(init_prob_sexp) != (R_xlen_t)k) {
    error("`init_prob` must be a numeric vector of length k.");
  }

  const double *log_lik = REAL(log_lik_sexp);
  const double *P_arr = REAL(P_arr_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  SEXP filt_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP pred_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP log_ft_sexp = PROTECT(allocVector(REALSXP, nr));
  double *lw = (double *)R_alloc((size_t)k, sizeof(double));
  double *filt = REAL(filt_sexp);
  double *pred = REAL(pred_sexp);
  double *log_ft_vec = REAL(log_ft_sexp);

  double ll = 0.0;
  const double eps_prob = 1e-300;
  int failed = 0;

  for (int t = 0; t < nr; ++t) {
    int is_missing = 0;
    int has_nan = 0;
    for (int j = 0; j < k; ++j) {
      const double v = MAT(log_lik, t, j, nr);
      if (ISNA(v)) {
        is_missing = 1;
        break;
      }
      if (ISNAN(v)) {
        has_nan = 1;
      }
    }

    double max_lw = R_NegInf;
    double pred_sum = 0.0;

    for (int j = 0; j < k; ++j) {
      double p_pred = 0.0;
      if (t == 0) {
        p_pred = init_prob[j];
      } else {
        for (int i = 0; i < k; ++i) {
          p_pred += ARR3(P_arr, j, i, t, k) * MAT(filt, t - 1, i, nr);
        }
      }
      if (ISNAN(p_pred)) {
        has_nan = 1;
        p_pred = eps_prob;
      } else if (p_pred < eps_prob) {
        p_pred = eps_prob;
      }
      MAT(pred, t, j, nr) = p_pred;
      pred_sum += p_pred;
      if (!is_missing && !has_nan) {
        lw[j] = log(p_pred) + MAT(log_lik, t, j, nr);
        if (ISNAN(lw[j])) {
          has_nan = 1;
        } else if (lw[j] > max_lw) {
          max_lw = lw[j];
        }
      }
    }

    if (is_missing && !has_nan) {
      log_ft_vec[t] = 0.0;
      for (int j = 0; j < k; ++j) {
        MAT(filt, t, j, nr) = MAT(pred, t, j, nr) / pred_sum;
      }
      continue;
    }

    if (has_nan || !R_FINITE(max_lw)) {
      ll = -(double)nr * 100.0;
      failed = 1;
      for (int tt = t; tt < nr; ++tt) {
        log_ft_vec[tt] = -100.0;
        for (int j = 0; j < k; ++j) {
          MAT(filt, tt, j, nr) = 1.0 / (double)k;
          if (tt > t || has_nan) {
            MAT(pred, tt, j, nr) = 1.0 / (double)k;
          }
        }
      }
      break;
    }

    double sum_exp = 0.0;
    for (int j = 0; j < k; ++j) {
      sum_exp += exp(lw[j] - max_lw);
    }

    const double log_ft = max_lw + log(sum_exp);
    log_ft_vec[t] = log_ft;
    ll += log_ft;

    for (int j = 0; j < k; ++j) {
      MAT(filt, t, j, nr) = exp(lw[j] - log_ft);
    }
  }

  if (!failed && !R_FINITE(ll)) {
    ll = -(double)nr * 100.0;
  }

  SEXP ll_sexp = PROTECT(ScalarReal(ll));
  SEXP out = PROTECT(allocVector(VECSXP, 4));
  SET_VECTOR_ELT(out, 0, ll_sexp);
  SET_VECTOR_ELT(out, 1, filt_sexp);
  SET_VECTOR_ELT(out, 2, pred_sexp);
  SET_VECTOR_ELT(out, 3, log_ft_sexp);

  SEXP nms = PROTECT(allocVector(STRSXP, 4));
  SET_STRING_ELT(nms, 0, mkChar("ll"));
  SET_STRING_ELT(nms, 1, mkChar("filt_prob"));
  SET_STRING_ELT(nms, 2, mkChar("pred_prob"));
  SET_STRING_ELT(nms, 3, mkChar("log_ft"));
  setAttrib(out, R_NamesSymbol, nms);

  UNPROTECT(6);
  return out;
}

/*
 * Sparse O(T * M * k) log-space Hamilton filter for exact MSM(k)-AR(p).
 * log_lik: nr x M double matrix
 * P: k x k double transition matrix (P[i, j] = P(S_t = i | S_{t-1} = j))
 * from_map: M x k integer matrix of 1-based predecessor state indices in 1..M
 * s_cur, s_prev: length-M integer vectors of 1-based regime indices in 1..k
 * init_prob: length-M double vector of initial state probabilities
 */
SEXP hamilton_filter_sparse_c(SEXP log_lik_sexp, SEXP P_sexp,
                              SEXP from_map_sexp, SEXP s_cur_sexp,
                              SEXP s_prev_sexp, SEXP init_prob_sexp) {
  if (!isReal(log_lik_sexp) || !isMatrix(log_lik_sexp)) {
    error("`log_dens` must be a numeric matrix.");
  }
  const int nr = nrows(log_lik_sexp);
  const int M = ncols(log_lik_sexp);
  if (nr < 1 || M < 1) {
    error("`log_dens` must have at least 1 row and 1 column.");
  }
  if (!isReal(P_sexp) || !isMatrix(P_sexp) || nrows(P_sexp) < 1 || nrows(P_sexp) != ncols(P_sexp)) {
    error("`P` must be a non-empty square numeric matrix.");
  }
  const int k = nrows(P_sexp);
  if (!isInteger(from_map_sexp) || !isMatrix(from_map_sexp) ||
      nrows(from_map_sexp) != M || ncols(from_map_sexp) != k) {
    error("`from_map` must be an M x k integer matrix.");
  }
  if (!isInteger(s_cur_sexp) || xlength(s_cur_sexp) != (R_xlen_t)M ||
      !isInteger(s_prev_sexp) || xlength(s_prev_sexp) != (R_xlen_t)M) {
    error("`s_cur` and `s_prev` must be integer vectors of length M.");
  }
  if (!isReal(init_prob_sexp) || xlength(init_prob_sexp) != (R_xlen_t)M) {
    error("`init_prob` must be a numeric vector of length M.");
  }

  const double *log_lik = REAL(log_lik_sexp);
  const double *P = REAL(P_sexp);
  const int *from_map = INTEGER(from_map_sexp);
  const int *s_cur = INTEGER(s_cur_sexp);
  const int *s_prev = INTEGER(s_prev_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  /* Validate 1-based indices once before time loop */
  for (int m = 0; m < M; ++m) {
    if (s_cur[m] < 1 || s_cur[m] > k || s_prev[m] < 1 || s_prev[m] > k) {
      error("`s_cur` and `s_prev` indices must be in 1..k.");
    }
    for (int c = 0; c < k; ++c) {
      const int idx = MAT(from_map, m, c, M);
      if (idx < 1 || idx > M) {
        error("`from_map` entries must be in 1..M.");
      }
    }
  }

  SEXP filt_sexp = PROTECT(allocMatrix(REALSXP, nr, M));
  SEXP pred_sexp = PROTECT(allocMatrix(REALSXP, nr, M));
  SEXP log_ft_sexp = PROTECT(allocVector(REALSXP, nr));
  double *lw = (double *)R_alloc((size_t)M, sizeof(double));
  double *p_trans = (double *)R_alloc((size_t)M, sizeof(double));
  double *filt = REAL(filt_sexp);
  double *pred = REAL(pred_sexp);
  double *log_ft_vec = REAL(log_ft_sexp);

  for (int m = 0; m < M; ++m) {
    p_trans[m] = MAT(P, s_cur[m] - 1, s_prev[m] - 1, k);
  }

  double ll = 0.0;
  const double eps_prob = 1e-300;
  int failed = 0;

  for (int t = 0; t < nr; ++t) {
    int is_missing = 0;
    int has_nan = 0;
    for (int m = 0; m < M; ++m) {
      const double v = MAT(log_lik, t, m, nr);
      if (ISNA(v)) {
        is_missing = 1;
        break;
      }
      if (ISNAN(v)) {
        has_nan = 1;
      }
    }

    double max_lw = R_NegInf;
    double pred_sum = 0.0;

    for (int m = 0; m < M; ++m) {
      double p_pred = 0.0;
      if (t == 0) {
        p_pred = init_prob[m];
      } else {
        double sum_prev = 0.0;
        for (int c = 0; c < k; ++c) {
          const int m_from = MAT(from_map, m, c, M) - 1;
          sum_prev += MAT(filt, t - 1, m_from, nr);
        }
        p_pred = p_trans[m] * sum_prev;
      }
      if (ISNAN(p_pred)) {
        has_nan = 1;
        p_pred = eps_prob;
      } else if (p_pred < eps_prob) {
        p_pred = eps_prob;
      }
      MAT(pred, t, m, nr) = p_pred;
      pred_sum += p_pred;
      if (!is_missing && !has_nan) {
        lw[m] = log(p_pred) + MAT(log_lik, t, m, nr);
        if (ISNAN(lw[m])) {
          has_nan = 1;
        } else if (lw[m] > max_lw) {
          max_lw = lw[m];
        }
      }
    }

    if (is_missing && !has_nan) {
      log_ft_vec[t] = 0.0;
      for (int m = 0; m < M; ++m) {
        MAT(filt, t, m, nr) = MAT(pred, t, m, nr) / pred_sum;
      }
      continue;
    }

    if (has_nan || !R_FINITE(max_lw)) {
      ll = -(double)nr * 100.0;
      failed = 1;
      for (int tt = t; tt < nr; ++tt) {
        log_ft_vec[tt] = -100.0;
        for (int m = 0; m < M; ++m) {
          MAT(filt, tt, m, nr) = 1.0 / (double)M;
          if (tt > t || has_nan) {
            MAT(pred, tt, m, nr) = 1.0 / (double)M;
          }
        }
      }
      break;
    }

    double sum_exp = 0.0;
    for (int m = 0; m < M; ++m) {
      sum_exp += exp(lw[m] - max_lw);
    }

    const double log_ft = max_lw + log(sum_exp);
    log_ft_vec[t] = log_ft;
    ll += log_ft;

    for (int m = 0; m < M; ++m) {
      MAT(filt, t, m, nr) = exp(lw[m] - log_ft);
    }
  }

  if (!failed && !R_FINITE(ll)) {
    ll = -(double)nr * 100.0;
  }

  SEXP ll_sexp = PROTECT(ScalarReal(ll));
  SEXP out = PROTECT(allocVector(VECSXP, 4));
  SET_VECTOR_ELT(out, 0, ll_sexp);
  SET_VECTOR_ELT(out, 1, filt_sexp);
  SET_VECTOR_ELT(out, 2, pred_sexp);
  SET_VECTOR_ELT(out, 3, log_ft_sexp);

  SEXP nms = PROTECT(allocVector(STRSXP, 4));
  SET_STRING_ELT(nms, 0, mkChar("ll"));
  SET_STRING_ELT(nms, 1, mkChar("filt_prob"));
  SET_STRING_ELT(nms, 2, mkChar("pred_prob"));
  SET_STRING_ELT(nms, 3, mkChar("log_ft"));
  setAttrib(out, R_NamesSymbol, nms);

  UNPROTECT(6);
  return out;
}

/*
 * Backward Kim (1994) smoother for constant transition matrix P.
 */
SEXP kim_smoother_c(SEXP filt_sexp, SEXP pred_sexp, SEXP P_sexp) {
  if (!isReal(filt_sexp) || !isMatrix(filt_sexp)) {
    error("`filt_prob` must be a numeric matrix.");
  }
  const int nr = nrows(filt_sexp);
  const int k = ncols(filt_sexp);
  if (nr < 1 || k < 1) {
    error("`filt_prob` must have at least 1 row and 1 column.");
  }
  if (!isReal(pred_sexp) || !isMatrix(pred_sexp) || nrows(pred_sexp) != nr || ncols(pred_sexp) != k) {
    error("`pred_prob` must be an nr x k numeric matrix.");
  }
  if (!isReal(P_sexp) || !isMatrix(P_sexp) || nrows(P_sexp) != k || ncols(P_sexp) != k) {
    error("`P` must be a k x k numeric matrix.");
  }
  const double *filt = REAL(filt_sexp);
  const double *pred = REAL(pred_sexp);
  const double *P = REAL(P_sexp);

  SEXP smooth_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  double *smooth = REAL(smooth_sexp);

  for (int j = 0; j < k; ++j) {
    MAT(smooth, nr - 1, j, nr) = MAT(filt, nr - 1, j, nr);
  }

  for (int t = nr - 2; t >= 0; --t) {
    double row_sum = 0.0;
    for (int j1 = 0; j1 < k; ++j1) {
      double acc = 0.0;
      for (int j2 = 0; j2 < k; ++j2) {
        const double denom = MAT(pred, t + 1, j2, nr);
        if (denom > 0.0) {
          acc += MAT(smooth, t + 1, j2, nr) * MAT(P, j2, j1, k) / denom;
        }
      }
      const double val = MAT(filt, t, j1, nr) * acc;
      MAT(smooth, t, j1, nr) = val;
      row_sum += val;
    }
    if (row_sum > 0.0) {
      for (int j1 = 0; j1 < k; ++j1) {
        MAT(smooth, t, j1, nr) /= row_sum;
      }
    } else {
      double filt_sum = 0.0;
      for (int j1 = 0; j1 < k; ++j1) {
        const double fv = MAT(filt, t, j1, nr);
        if (R_FINITE(fv) && fv > 0.0) filt_sum += fv;
      }
      if (filt_sum > 0.0) {
        for (int j1 = 0; j1 < k; ++j1) {
          const double fv = MAT(filt, t, j1, nr);
          MAT(smooth, t, j1, nr) = (R_FINITE(fv) && fv > 0.0) ? (fv / filt_sum) : 0.0;
        }
      } else {
        for (int j1 = 0; j1 < k; ++j1) {
          MAT(smooth, t, j1, nr) = 1.0 / (double)k;
        }
      }
    }
  }

  UNPROTECT(1);
  return smooth_sexp;
}

/*
 * Backward Kim (1994) smoother for time-varying transition matrices P_arr (k x k x nr).
 */
SEXP kim_smoother_tvtp_c(SEXP filt_sexp, SEXP pred_sexp, SEXP P_arr_sexp) {
  if (!isReal(filt_sexp) || !isMatrix(filt_sexp)) {
    error("`filt_prob` must be a numeric matrix.");
  }
  const int nr = nrows(filt_sexp);
  const int k = ncols(filt_sexp);
  if (nr < 1 || k < 1) {
    error("`filt_prob` must have at least 1 row and 1 column.");
  }
  if (!isReal(pred_sexp) || !isMatrix(pred_sexp) || nrows(pred_sexp) != nr || ncols(pred_sexp) != k) {
    error("`pred_prob` must be an nr x k numeric matrix.");
  }
  const R_xlen_t expected_p_len = (R_xlen_t)k * (R_xlen_t)k * (R_xlen_t)nr;
  if (!isReal(P_arr_sexp) || xlength(P_arr_sexp) != expected_p_len) {
    error("`P_arr` must be a numeric array of dimension k x k x nr.");
  }
  const double *filt = REAL(filt_sexp);
  const double *pred = REAL(pred_sexp);
  const double *P_arr = REAL(P_arr_sexp);

  SEXP smooth_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  double *smooth = REAL(smooth_sexp);

  for (int j = 0; j < k; ++j) {
    MAT(smooth, nr - 1, j, nr) = MAT(filt, nr - 1, j, nr);
  }

  for (int t = nr - 2; t >= 0; --t) {
    double row_sum = 0.0;
    for (int j1 = 0; j1 < k; ++j1) {
      double acc = 0.0;
      for (int j2 = 0; j2 < k; ++j2) {
        const double denom = MAT(pred, t + 1, j2, nr);
        if (denom > 0.0) {
          acc += MAT(smooth, t + 1, j2, nr) * ARR3(P_arr, j2, j1, t + 1, k) / denom;
        }
      }
      const double val = MAT(filt, t, j1, nr) * acc;
      MAT(smooth, t, j1, nr) = val;
      row_sum += val;
    }
    if (row_sum > 0.0) {
      for (int j1 = 0; j1 < k; ++j1) {
        MAT(smooth, t, j1, nr) /= row_sum;
      }
    } else {
      double filt_sum = 0.0;
      for (int j1 = 0; j1 < k; ++j1) {
        const double fv = MAT(filt, t, j1, nr);
        if (R_FINITE(fv) && fv > 0.0) filt_sum += fv;
      }
      if (filt_sum > 0.0) {
        for (int j1 = 0; j1 < k; ++j1) {
          const double fv = MAT(filt, t, j1, nr);
          MAT(smooth, t, j1, nr) = (R_FINITE(fv) && fv > 0.0) ? (fv / filt_sum) : 0.0;
        }
      } else {
        for (int j1 = 0; j1 < k; ++j1) {
          MAT(smooth, t, j1, nr) = 1.0 / (double)k;
        }
      }
    }
  }

  UNPROTECT(1);
  return smooth_sexp;
}

/*
 * Pairwise joint smoothed probabilities summed over t = 1..nr-1 for EM M-step.
 * Returns k x k matrix J where J[j2, j1] = sum_{t=1}^{nr-1} P(S_t = j2, S_{t-1} = j1 | Y_T).
 */
SEXP kim_joint_sum_c(SEXP filt_sexp, SEXP pred_sexp, SEXP smooth_sexp, SEXP P_sexp) {
  if (!isReal(filt_sexp) || !isMatrix(filt_sexp)) {
    error("`filt_prob` must be a numeric matrix.");
  }
  const int nr = nrows(filt_sexp);
  const int k = ncols(filt_sexp);
  if (nr < 1 || k < 1) {
    error("`filt_prob` must have at least 1 row and 1 column.");
  }
  if (!isReal(pred_sexp) || !isMatrix(pred_sexp) || nrows(pred_sexp) != nr || ncols(pred_sexp) != k) {
    error("`pred_prob` must be an nr x k numeric matrix.");
  }
  if (!isReal(smooth_sexp) || !isMatrix(smooth_sexp) || nrows(smooth_sexp) != nr || ncols(smooth_sexp) != k) {
    error("`smooth_prob` must be an nr x k numeric matrix.");
  }
  if (!isReal(P_sexp) || !isMatrix(P_sexp) || nrows(P_sexp) != k || ncols(P_sexp) != k) {
    error("`P` must be a k x k numeric matrix.");
  }
  const double *filt = REAL(filt_sexp);
  const double *pred = REAL(pred_sexp);
  const double *smooth = REAL(smooth_sexp);
  const double *P = REAL(P_sexp);

  SEXP joint_sexp = PROTECT(allocMatrix(REALSXP, k, k));
  double *joint = REAL(joint_sexp);
  const R_xlen_t kk = (R_xlen_t)k * (R_xlen_t)k;
  for (R_xlen_t idx = 0; idx < kk; ++idx) {
    joint[idx] = 0.0;
  }

  for (int t = 1; t < nr; ++t) {
    for (int j2 = 0; j2 < k; ++j2) {
      const double denom = MAT(pred, t, j2, nr);
      if (denom > 0.0) {
        const double factor = MAT(smooth, t, j2, nr) / denom;
        for (int j1 = 0; j1 < k; ++j1) {
          MAT(joint, j2, j1, k) += factor * MAT(P, j2, j1, k) * MAT(filt, t - 1, j1, nr);
        }
      }
    }
  }

  UNPROTECT(1);
  return joint_sexp;
}

/*
 * Simulate Markov chain one-hot state matrix using initial probabilities init_prob.
 */
SEXP simulate_states_c(SEXP nr_sexp, SEXP P_sexp, SEXP u_sexp, SEXP init_prob_sexp) {
  const int nr = asInteger(nr_sexp);
  if (nr == NA_INTEGER || nr < 1) {
    error("`nr` must be a positive integer >= 1.");
  }
  if (!isReal(P_sexp) || !isMatrix(P_sexp) || nrows(P_sexp) < 1 || nrows(P_sexp) != ncols(P_sexp)) {
    error("`P` must be a non-empty square numeric matrix.");
  }
  const int k = nrows(P_sexp);
  if (!isReal(u_sexp) || xlength(u_sexp) < (R_xlen_t)nr) {
    error("`u` must be a numeric vector of length at least nr.");
  }
  if (!isReal(init_prob_sexp) || xlength(init_prob_sexp) != (R_xlen_t)k) {
    error("`init_prob` must be a numeric vector of length k.");
  }
  const double *P = REAL(P_sexp);
  const double *u = REAL(u_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  SEXP states_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  double *states = REAL(states_sexp);

  const R_xlen_t total_len = (R_xlen_t)nr * (R_xlen_t)k;
  for (R_xlen_t idx = 0; idx < total_len; ++idx) {
    states[idx] = 0.0;
  }

  int cur = k - 1;
  {
    const double r0 = u[0];
    double cum0 = 0.0;
    for (int j = 0; j < k; ++j) {
      cum0 += init_prob[j];
      if (r0 <= cum0) {
        cur = j;
        break;
      }
    }
  }
  MAT(states, 0, cur, nr) = 1.0;

  for (int t = 1; t < nr; ++t) {
    const double r = u[t];
    double cum = 0.0;
    int next_state = k - 1;
    for (int j = 0; j < k; ++j) {
      cum += MAT(P, j, cur, k);
      if (r <= cum) {
        next_state = j;
        break;
      }
    }
    MAT(states, t, next_state, nr) = 1.0;
    cur = next_state;
  }

  UNPROTECT(1);
  return states_sexp;
}

/*
 * Fast Multivariate Normal log-density evaluation given residual matrix E (nr x nEq)
 * and upper-triangular Cholesky factor R_chol (nEq x nEq, where Sigma = R_chol' R_chol).
 */
SEXP mvn_log_density_c(SEXP E_sexp, SEXP R_chol_sexp) {
  if (!isReal(E_sexp) || !isMatrix(E_sexp)) {
    error("`E` must be a numeric matrix.");
  }
  const int nr = nrows(E_sexp);
  const int p = ncols(E_sexp);
  if (nr < 1 || p < 1) {
    error("`E` must have at least 1 row and 1 column.");
  }
  if (!isReal(R_chol_sexp) || !isMatrix(R_chol_sexp) || nrows(R_chol_sexp) != p || ncols(R_chol_sexp) != p) {
    error("`R_chol` must be a p x p numeric matrix.");
  }
  const double *E = REAL(E_sexp);
  const double *R = REAL(R_chol_sexp);

  SEXP out_sexp = PROTECT(allocVector(REALSXP, nr));
  double *z = (double *)R_alloc((size_t)p, sizeof(double));
  double *out = REAL(out_sexp);

  double log_det = 0.0;
  for (int i = 0; i < p; ++i) {
    const double d = MAT(R, i, i, p);
    if (d <= 0.0 || !R_FINITE(d)) {
      for (int t = 0; t < nr; ++t) out[t] = -1e6;
      UNPROTECT(1);
      return out_sexp;
    }
    log_det += log(d);
  }
  const double const_term = -0.5 * ((double)p * log(2.0 * M_PI) + 2.0 * log_det);

  for (int t = 0; t < nr; ++t) {
    double quad = 0.0;
    /* Forward solve R' z = e_t (R is upper triangular, so R' is lower triangular) */
    for (int i = 0; i < p; ++i) {
      double acc = MAT(E, t, i, nr);
      for (int j = 0; j < i; ++j) {
        acc -= MAT(R, j, i, p) * z[j];
      }
      z[i] = acc / MAT(R, i, i, p);
      quad += z[i] * z[i];
    }
    out[t] = const_term - 0.5 * quad;
  }

  UNPROTECT(1);
  return out_sexp;
}

/*
 * Fast Multivariate Student-t log-density evaluation given residual matrix E (nr x nEq),
 * upper-triangular Cholesky factor R_chol (Sigma = R_chol' R_chol), and scalar df > 0.
 */
SEXP mvt_log_density_c(SEXP E_sexp, SEXP R_chol_sexp, SEXP df_sexp) {
  if (!isReal(E_sexp) || !isMatrix(E_sexp)) {
    error("`E` must be a numeric matrix.");
  }
  const int nr = nrows(E_sexp);
  const int p = ncols(E_sexp);
  if (nr < 1 || p < 1) {
    error("`E` must have at least 1 row and 1 column.");
  }
  if (!isReal(R_chol_sexp) || !isMatrix(R_chol_sexp) || nrows(R_chol_sexp) != p || ncols(R_chol_sexp) != p) {
    error("`R_chol` must be a p x p numeric matrix.");
  }
  if ((!isReal(df_sexp) && !isInteger(df_sexp)) || xlength(df_sexp) < 1) {
    error("`df` must be a numeric scalar.");
  }
  const double *E = REAL(E_sexp);
  const double *R = REAL(R_chol_sexp);
  const double v = asReal(df_sexp);

  SEXP out_sexp = PROTECT(allocVector(REALSXP, nr));
  double *z = (double *)R_alloc((size_t)p, sizeof(double));
  double *out = REAL(out_sexp);

  if (!R_FINITE(v) || v <= 0.0) {
    for (int t = 0; t < nr; ++t) out[t] = -1e6;
    UNPROTECT(1);
    return out_sexp;
  }

  double log_det = 0.0;
  for (int i = 0; i < p; ++i) {
    const double d = MAT(R, i, i, p);
    if (d <= 0.0 || !R_FINITE(d)) {
      for (int t = 0; t < nr; ++t) out[t] = -1e6;
      UNPROTECT(1);
      return out_sexp;
    }
    log_det += log(d);
  }

  const double half_vp = 0.5 * (v + (double)p);
  const double const_term = lgammafn(half_vp) - lgammafn(0.5 * v)
    - 0.5 * (double)p * log(M_PI * v) - log_det;

  for (int t = 0; t < nr; ++t) {
    double quad = 0.0;
    for (int i = 0; i < p; ++i) {
      double acc = MAT(E, t, i, nr);
      for (int j = 0; j < i; ++j) {
        acc -= MAT(R, j, i, p) * z[j];
      }
      z[i] = acc / MAT(R, i, i, p);
      quad += z[i] * z[i];
    }
    out[t] = const_term - half_vp * log1p(quad / v);
  }

  UNPROTECT(1);
  return out_sexp;
}

/*
 * Log-space Viterbi algorithm for constant transition matrix P.
 * Returns 1-indexed integer vector of most likely state path.
 */
SEXP viterbi_c(SEXP log_lik_sexp, SEXP P_sexp, SEXP init_prob_sexp) {
  if (!isReal(log_lik_sexp) || !isMatrix(log_lik_sexp)) {
    error("`log_lik` must be a numeric matrix.");
  }
  const int nr = nrows(log_lik_sexp);
  const int k = ncols(log_lik_sexp);
  if (nr < 1 || k < 1) {
    error("`log_lik` must have at least 1 row and 1 column.");
  }
  if (!isReal(P_sexp) || !isMatrix(P_sexp) || nrows(P_sexp) != k || ncols(P_sexp) != k) {
    error("`P` must be a k x k numeric matrix.");
  }
  if (!isReal(init_prob_sexp) || xlength(init_prob_sexp) != (R_xlen_t)k) {
    error("`init_prob` must be a numeric vector of length k.");
  }
  const double *log_lik = REAL(log_lik_sexp);
  const double *P = REAL(P_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  const double eps_prob = 1e-300;
  double *delta_prev = (double *)R_alloc((size_t)k, sizeof(double));
  double *delta_curr = (double *)R_alloc((size_t)k, sizeof(double));
  double *logP = (double *)R_alloc((size_t)k * (size_t)k, sizeof(double));
  int *psi = (int *)R_alloc((size_t)nr * (size_t)k, sizeof(int));

  const R_xlen_t kk = (R_xlen_t)k * (R_xlen_t)k;
  for (R_xlen_t idx = 0; idx < kk; ++idx) {
    const double pval = (ISNAN(P[idx]) || P[idx] < eps_prob) ? eps_prob : P[idx];
    logP[idx] = log(pval);
  }

  for (int j = 0; j < k; ++j) {
    const double ip = (ISNAN(init_prob[j]) || init_prob[j] < eps_prob) ? eps_prob : init_prob[j];
    const double ll0 = MAT(log_lik, 0, j, nr);
    const double emit = ISNA(ll0) ? 0.0 : (ISNAN(ll0) ? -1e100 : ll0);
    delta_prev[j] = log(ip) + emit;
    MAT(psi, 0, j, nr) = 0;
  }

  for (int t = 1; t < nr; ++t) {
    for (int j = 0; j < k; ++j) {
      double best_val = R_NegInf;
      int best_i = 0;
      for (int i = 0; i < k; ++i) {
        const double cand = delta_prev[i] + MAT(logP, j, i, k);
        if (cand > best_val) {
          best_val = cand;
          best_i = i;
        }
      }
      const double llt = MAT(log_lik, t, j, nr);
      const double emit = ISNA(llt) ? 0.0 : (ISNAN(llt) ? -1e100 : llt);
      delta_curr[j] = best_val + emit;
      MAT(psi, t, j, nr) = best_i;
    }
    for (int j = 0; j < k; ++j) {
      delta_prev[j] = delta_curr[j];
    }
  }

  SEXP path_sexp = PROTECT(allocVector(INTSXP, nr));
  int *path = INTEGER(path_sexp);

  int best_last = 0;
  double best_val = delta_prev[0];
  for (int j = 1; j < k; ++j) {
    if (delta_prev[j] > best_val) {
      best_val = delta_prev[j];
      best_last = j;
    }
  }
  path[nr - 1] = best_last + 1;
  for (int t = nr - 2; t >= 0; --t) {
    const int prev_s = MAT(psi, t + 1, path[t + 1] - 1, nr);
    path[t] = prev_s + 1;
  }

  UNPROTECT(1);
  return path_sexp;
}

/*
 * Log-space Viterbi algorithm for time-varying transition matrices P_arr (k x k x nr).
 */
SEXP viterbi_tvtp_c(SEXP log_lik_sexp, SEXP P_arr_sexp, SEXP init_prob_sexp) {
  if (!isReal(log_lik_sexp) || !isMatrix(log_lik_sexp)) {
    error("`log_lik` must be a numeric matrix.");
  }
  const int nr = nrows(log_lik_sexp);
  const int k = ncols(log_lik_sexp);
  if (nr < 1 || k < 1) {
    error("`log_lik` must have at least 1 row and 1 column.");
  }
  const R_xlen_t expected_p_len = (R_xlen_t)k * (R_xlen_t)k * (R_xlen_t)nr;
  if (!isReal(P_arr_sexp) || xlength(P_arr_sexp) != expected_p_len) {
    error("`P_arr` must be a numeric array of dimension k x k x nr.");
  }
  if (!isReal(init_prob_sexp) || xlength(init_prob_sexp) != (R_xlen_t)k) {
    error("`init_prob` must be a numeric vector of length k.");
  }
  const double *log_lik = REAL(log_lik_sexp);
  const double *P_arr = REAL(P_arr_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  const double eps_prob = 1e-300;
  double *delta_prev = (double *)R_alloc((size_t)k, sizeof(double));
  double *delta_curr = (double *)R_alloc((size_t)k, sizeof(double));
  int *psi = (int *)R_alloc((size_t)nr * (size_t)k, sizeof(int));

  for (int j = 0; j < k; ++j) {
    const double ip = (ISNAN(init_prob[j]) || init_prob[j] < eps_prob) ? eps_prob : init_prob[j];
    const double ll0 = MAT(log_lik, 0, j, nr);
    const double emit = ISNA(ll0) ? 0.0 : (ISNAN(ll0) ? -1e100 : ll0);
    delta_prev[j] = log(ip) + emit;
    MAT(psi, 0, j, nr) = 0;
  }

  for (int t = 1; t < nr; ++t) {
    for (int j = 0; j < k; ++j) {
      double best_val = R_NegInf;
      int best_i = 0;
      for (int i = 0; i < k; ++i) {
        const double p_ji = ARR3(P_arr, j, i, t, k);
        const double lp = log((ISNAN(p_ji) || p_ji < eps_prob) ? eps_prob : p_ji);
        const double cand = delta_prev[i] + lp;
        if (cand > best_val) {
          best_val = cand;
          best_i = i;
        }
      }
      const double llt = MAT(log_lik, t, j, nr);
      const double emit = ISNA(llt) ? 0.0 : (ISNAN(llt) ? -1e100 : llt);
      delta_curr[j] = best_val + emit;
      MAT(psi, t, j, nr) = best_i;
    }
    for (int j = 0; j < k; ++j) {
      delta_prev[j] = delta_curr[j];
    }
  }

  SEXP path_sexp = PROTECT(allocVector(INTSXP, nr));
  int *path = INTEGER(path_sexp);

  int best_last = 0;
  double best_val = delta_prev[0];
  for (int j = 1; j < k; ++j) {
    if (delta_prev[j] > best_val) {
      best_val = delta_prev[j];
      best_last = j;
    }
  }
  path[nr - 1] = best_last + 1;
  for (int t = nr - 2; t >= 0; --t) {
    const int prev_s = MAT(psi, t + 1, path[t + 1] - 1, nr);
    path[t] = prev_s + 1;
  }

  UNPROTECT(1);
  return path_sexp;
}

/*
 * Fast univariate log-density evaluation across k regimes for Normal (0), Student-t (1),
 * GED (2), and their mean-0 standardized Fernandez-Steel skewed counterparts (when skew[j] != 1.0).
 * Handles NA entries in dep by emitting NA_REAL so the Hamilton filter skips the observation update.
 */
SEXP univariate_log_densities_c(SEXP dep_sexp, SEXP cond_mean_sexp,
                                SEXP sigma_sexp, SEXP dist_param_sexp,
                                SEXP dist_code_sexp, SEXP skew_sexp) {
  if (!isReal(cond_mean_sexp) || !isMatrix(cond_mean_sexp)) {
    error("`cond_mean` must be a numeric matrix.");
  }
  const int nr = nrows(cond_mean_sexp);
  const int k = ncols(cond_mean_sexp);
  if (nr < 1 || k < 1) {
    error("`cond_mean` must have at least 1 row and 1 column.");
  }
  if (!isReal(dep_sexp) || xlength(dep_sexp) != (R_xlen_t)nr) {
    error("`dep` must be a numeric vector of length nr.");
  }
  if (!isReal(sigma_sexp) || xlength(sigma_sexp) != (R_xlen_t)k ||
      !isReal(dist_param_sexp) || xlength(dist_param_sexp) != (R_xlen_t)k ||
      !isReal(skew_sexp) || xlength(skew_sexp) != (R_xlen_t)k) {
    error("`sigma`, `dist_param`, and `skew` must be numeric vectors of length k.");
  }
  const double *dep = REAL(dep_sexp);
  const double *cm = REAL(cond_mean_sexp);
  const double *sigma = REAL(sigma_sexp);
  const double *dparam = REAL(dist_param_sexp);
  const double *skew = REAL(skew_sexp);
  const int dcode = asInteger(dist_code_sexp);

  SEXP ll_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  double *ll = REAL(ll_sexp);
  const double log_sqrt_2pi = 0.5 * log(2.0 * M_PI);
  const double log2_val = log(2.0);
  const double sqrt_2_over_pi = sqrt(2.0 / M_PI);

  for (int j = 0; j < k; ++j) {
    const double sig = sigma[j];
    const double xi = skew[j];
    if (!R_FINITE(sig) || sig <= 0.0 || !R_FINITE(xi) || xi <= 0.0) {
      for (int t = 0; t < nr; ++t) {
        MAT(ll, t, j, nr) = ISNA(dep[t]) ? NA_REAL : -1e6;
      }
      continue;
    }
    const double log_sig = log(sig);
    const int is_skew = (xi != 1.0);
    const double log_skew_norm = is_skew ? log(2.0 / (xi + 1.0 / xi)) : 0.0;
    const double inv_xi = is_skew ? (1.0 / xi) : 1.0;

    if (dcode == 0) {
      const double ez = is_skew ? (sqrt_2_over_pi * (xi - inv_xi)) : 0.0;
      const double c0 = -log_sqrt_2pi - log_sig + log_skew_norm;
      for (int t = 0; t < nr; ++t) {
        const double y = dep[t];
        if (ISNA(y)) {
          MAT(ll, t, j, nr) = NA_REAL;
        } else {
          double z = (y - MAT(cm, t, j, nr)) / sig + ez;
          if (is_skew) z = (z >= 0.0) ? (z * inv_xi) : (z * xi);
          MAT(ll, t, j, nr) = c0 - 0.5 * z * z;
        }
      }
    } else if (dcode == 1) {
      const double df_j = dparam[j];
      if (!R_FINITE(df_j) || df_j <= (is_skew ? 1.0 : 0.0)) {
        for (int t = 0; t < nr; ++t) {
          MAT(ll, t, j, nr) = ISNA(dep[t]) ? NA_REAL : -1e6;
        }
        continue;
      }
      const double M1 = is_skew
        ? (sqrt(df_j / M_PI) * exp(lgammafn(0.5 * (df_j - 1.0)) - lgammafn(0.5 * df_j)))
        : 0.0;
      if (is_skew && !R_FINITE(M1)) {
        for (int t = 0; t < nr; ++t) {
          MAT(ll, t, j, nr) = ISNA(dep[t]) ? NA_REAL : -1e6;
        }
        continue;
      }
      const double ez = is_skew ? (M1 * (xi - inv_xi)) : 0.0;
      const double half_vp1 = 0.5 * (df_j + 1.0);
      const double c1 = lgammafn(half_vp1) - lgammafn(0.5 * df_j)
        - 0.5 * log(M_PI * df_j) - log_sig + log_skew_norm;
      const double inv_df = 1.0 / df_j;
      for (int t = 0; t < nr; ++t) {
        const double y = dep[t];
        if (ISNA(y)) {
          MAT(ll, t, j, nr) = NA_REAL;
        } else {
          double z = (y - MAT(cm, t, j, nr)) / sig + ez;
          if (is_skew) z = (z >= 0.0) ? (z * inv_xi) : (z * xi);
          MAT(ll, t, j, nr) = c1 - half_vp1 * log1p((z * z) * inv_df);
        }
      }
    } else if (dcode == 2) {
      const double K_j = dparam[j];
      if (!R_FINITE(K_j) || K_j <= 0.0) {
        for (int t = 0; t < nr; ++t) {
          MAT(ll, t, j, nr) = ISNA(dep[t]) ? NA_REAL : -1e6;
        }
        continue;
      }
      const double M1 = is_skew ? exp(K_j * log2_val + lgammafn(2.0 * K_j) - lgammafn(K_j)) : 0.0;
      if (is_skew && !R_FINITE(M1)) {
        for (int t = 0; t < nr; ++t) {
          MAT(ll, t, j, nr) = ISNA(dep[t]) ? NA_REAL : -1e6;
        }
        continue;
      }
      const double ez = is_skew ? (M1 * (xi - inv_xi)) : 0.0;
      const double inv_K = 1.0 / K_j;
      const double c_ged = -(K_j + 1.0) * log2_val - log_sig - lgammafn(K_j + 1.0) + log_skew_norm;
      for (int t = 0; t < nr; ++t) {
        const double y = dep[t];
        if (ISNA(y)) {
          MAT(ll, t, j, nr) = NA_REAL;
        } else {
          double z = (y - MAT(cm, t, j, nr)) / sig + ez;
          if (is_skew) z = (z >= 0.0) ? (z * inv_xi) : (z * xi);
          MAT(ll, t, j, nr) = c_ged - 0.5 * pow(fabs(z), inv_K);
        }
      }
    } else if (dcode == 3) {
      /* Asymmetric Laplace Distribution (ALD) for Markov-Switching Quantile Regression */
      const double tau = dparam[j];
      if (!R_FINITE(tau) || tau <= 0.0 || tau >= 1.0) {
        for (int t = 0; t < nr; ++t) {
          MAT(ll, t, j, nr) = ISNA(dep[t]) ? NA_REAL : -1e6;
        }
        continue;
      }
      const double c_ald = log(tau * (1.0 - tau)) - log_sig;
      const double inv_sig = 1.0 / sig;
      for (int t = 0; t < nr; ++t) {
        const double y = dep[t];
        if (ISNA(y)) {
          MAT(ll, t, j, nr) = NA_REAL;
        } else {
          const double u = y - MAT(cm, t, j, nr);
          const double rho = (u >= 0.0) ? (tau * u) : ((tau - 1.0) * u);
          MAT(ll, t, j, nr) = c_ald - rho * inv_sig;
        }
      }
    }
  }

  UNPROTECT(1);
  return ll_sexp;
}

/*
 * Score-Driven (GAS) Time-Varying Transition Probabilities Hamilton filter
 * (Bazzi, Blasques, Koopman & Lucas, 2017, JTSA).
 *
 * log_lik: nr x k matrix of state log-densities
 * omega, A, B: length k*(k-1) vectors ordered by origin j=0..k-1, target i=0..k-2
 * init_prob: length k vector of initial state probabilities
 */
SEXP hamilton_filter_gas_c(SEXP log_lik_sexp, SEXP omega_sexp, SEXP A_sexp,
                           SEXP B_sexp, SEXP init_prob_sexp) {
  if (!isReal(log_lik_sexp) || !isMatrix(log_lik_sexp)) {
    error("`log_lik` must be a numeric matrix.");
  }
  const int nr = nrows(log_lik_sexp);
  const int k = ncols(log_lik_sexp);
  if (nr < 1 || k < 2) {
    error("`log_lik` must have at least 1 row and 2 columns.");
  }
  const int d = k * (k - 1);
  if (!isReal(omega_sexp) || xlength(omega_sexp) != (R_xlen_t)d ||
      !isReal(A_sexp) || xlength(A_sexp) != (R_xlen_t)d ||
      !isReal(B_sexp) || xlength(B_sexp) != (R_xlen_t)d) {
    error("`omega`, `A`, and `B` must be numeric vectors of length k*(k-1).");
  }
  if (!isReal(init_prob_sexp) || xlength(init_prob_sexp) != (R_xlen_t)k) {
    error("`init_prob` must be a numeric vector of length k.");
  }

  const double *log_lik = REAL(log_lik_sexp);
  const double *omega = REAL(omega_sexp);
  const double *A = REAL(A_sexp);
  const double *B = REAL(B_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  SEXP filt_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP pred_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP log_ft_sexp = PROTECT(allocVector(REALSXP, nr));
  SEXP dims_p = PROTECT(allocVector(INTSXP, 3));
  INTEGER(dims_p)[0] = k;
  INTEGER(dims_p)[1] = k;
  INTEGER(dims_p)[2] = nr;
  SEXP P_arr_sexp = PROTECT(allocArray(REALSXP, dims_p));
  SEXP f_mat_sexp = PROTECT(allocMatrix(REALSXP, nr, d));

  double *filt = REAL(filt_sexp);
  double *pred = REAL(pred_sexp);
  double *log_ft_vec = REAL(log_ft_sexp);
  double *P_arr = REAL(P_arr_sexp);
  double *f_mat = REAL(f_mat_sexp);

  double *f_cur = (double *)R_alloc((size_t)d, sizeof(double));
  double *lw = (double *)R_alloc((size_t)k, sizeof(double));
  double *w_ratio = (double *)R_alloc((size_t)k, sizeof(double));
  double *logits = (double *)R_alloc((size_t)k, sizeof(double));

  /* Initialize f_cur to unconditional mean omega / (1 - B) */
  for (int m = 0; m < d; ++m) {
    double denom = 1.0 - B[m];
    if (fabs(denom) < 1e-4) denom = (denom >= 0.0) ? 1e-4 : -1e-4;
    double v = omega[m] / denom;
    if (v > 15.0) v = 15.0;
    if (v < -15.0) v = -15.0;
    f_cur[m] = v;
  }

  double ll = 0.0;
  const double eps_prob = 1e-300;
  int failed = 0;

  for (int t = 0; t < nr; ++t) {
    /* Record current logits and build P_t via column-wise softmax */
    for (int m = 0; m < d; ++m) {
      MAT(f_mat, t, m, nr) = f_cur[m];
    }
    for (int j = 0; j < k; ++j) {
      double max_l = 0.0;
      for (int i = 0; i < k - 1; ++i) {
        double v = f_cur[j * (k - 1) + i];
        logits[i] = v;
        if (v > max_l) max_l = v;
      }
      logits[k - 1] = 0.0;
      double sum_e = 0.0;
      for (int i = 0; i < k; ++i) {
        logits[i] = exp(logits[i] - max_l);
        sum_e += logits[i];
      }
      for (int i = 0; i < k; ++i) {
        ARR3(P_arr, i, j, t, k) = logits[i] / sum_e;
      }
    }

    int is_missing = 0;
    int has_nan = 0;
    for (int j = 0; j < k; ++j) {
      const double v = MAT(log_lik, t, j, nr);
      if (ISNA(v)) {
        is_missing = 1;
        break;
      }
      if (ISNAN(v)) has_nan = 1;
    }

    double max_lw = R_NegInf;
    double pred_sum = 0.0;
    for (int i = 0; i < k; ++i) {
      double p_pred = 0.0;
      if (t == 0) {
        p_pred = init_prob[i];
      } else {
        for (int j = 0; j < k; ++j) {
          p_pred += ARR3(P_arr, i, j, t, k) * MAT(filt, t - 1, j, nr);
        }
      }
      if (ISNAN(p_pred)) {
        has_nan = 1;
        p_pred = eps_prob;
      } else if (p_pred < eps_prob) {
        p_pred = eps_prob;
      }
      MAT(pred, t, i, nr) = p_pred;
      pred_sum += p_pred;
      if (!is_missing && !has_nan) {
        lw[i] = log(p_pred) + MAT(log_lik, t, i, nr);
        if (ISNAN(lw[i])) {
          has_nan = 1;
        } else if (lw[i] > max_lw) {
          max_lw = lw[i];
        }
      }
    }

    if (is_missing && !has_nan) {
      log_ft_vec[t] = 0.0;
      for (int i = 0; i < k; ++i) {
        MAT(filt, t, i, nr) = MAT(pred, t, i, nr) / pred_sum;
      }
      /* Zero score on missing observation */
      for (int m = 0; m < d; ++m) {
        double fn = omega[m] + B[m] * f_cur[m];
        if (fn > 15.0) fn = 15.0;
        if (fn < -15.0) fn = -15.0;
        f_cur[m] = fn;
      }
      continue;
    }

    if (has_nan || !R_FINITE(max_lw)) {
      ll = -(double)nr * 100.0;
      failed = 1;
      for (int tt = t; tt < nr; ++tt) {
        log_ft_vec[tt] = -100.0;
        for (int i = 0; i < k; ++i) {
          MAT(filt, tt, i, nr) = 1.0 / (double)k;
          if (tt > t || has_nan) MAT(pred, tt, i, nr) = 1.0 / (double)k;
        }
      }
      break;
    }

    double sum_exp = 0.0;
    for (int i = 0; i < k; ++i) {
      sum_exp += exp(lw[i] - max_lw);
    }
    const double log_ft = max_lw + log(sum_exp);
    log_ft_vec[t] = log_ft;
    ll += log_ft;
    for (int i = 0; i < k; ++i) {
      MAT(filt, t, i, nr) = exp(lw[i] - log_ft);
    }

    /* Exact score update for t >= 1 */
    if (t >= 1) {
      for (int r = 0; r < k; ++r) {
        double pr = MAT(pred, t, r, nr);
        w_ratio[r] = (pr > 1e-12) ? (MAT(filt, t, r, nr) / pr) : 0.0;
        if (w_ratio[r] > 1e4) w_ratio[r] = 1e4;
      }
      for (int j = 0; j < k; ++j) {
        const double prev_j = MAT(filt, t - 1, j, nr);
        double w_bar = 0.0;
        for (int r = 0; r < k; ++r) {
          w_bar += ARR3(P_arr, r, j, t, k) * w_ratio[r];
        }
        for (int i = 0; i < k - 1; ++i) {
          const int m = j * (k - 1) + i;
          const double score = prev_j * ARR3(P_arr, i, j, t, k) * (w_ratio[i] - w_bar);
          double fn = omega[m] + A[m] * score + B[m] * f_cur[m];
          if (fn > 15.0) fn = 15.0;
          if (fn < -15.0) fn = -15.0;
          f_cur[m] = fn;
        }
      }
    }
  }

  if (!failed && !R_FINITE(ll)) {
    ll = -(double)nr * 100.0;
  }

  SEXP ll_sexp = PROTECT(ScalarReal(ll));
  SEXP out = PROTECT(allocVector(VECSXP, 6));
  SET_VECTOR_ELT(out, 0, ll_sexp);
  SET_VECTOR_ELT(out, 1, filt_sexp);
  SET_VECTOR_ELT(out, 2, pred_sexp);
  SET_VECTOR_ELT(out, 3, log_ft_sexp);
  SET_VECTOR_ELT(out, 4, P_arr_sexp);
  SET_VECTOR_ELT(out, 5, f_mat_sexp);

  SEXP nms = PROTECT(allocVector(STRSXP, 6));
  SET_STRING_ELT(nms, 0, mkChar("ll"));
  SET_STRING_ELT(nms, 1, mkChar("filt_prob"));
  SET_STRING_ELT(nms, 2, mkChar("pred_prob"));
  SET_STRING_ELT(nms, 3, mkChar("log_ft"));
  SET_STRING_ELT(nms, 4, mkChar("P_arr"));
  SET_STRING_ELT(nms, 5, mkChar("f_mat"));
  setAttrib(out, R_NamesSymbol, nms);

  UNPROTECT(9);
  return out;
}

/*
 * Endogenous 2-regime Markov Switching Hamilton filter
 * (Kim, Piger & Startz, 2008, Journal of Econometrics).
 *
 * dep: length nr numeric vector
 * cond_mean: nr x 2 matrix of regime conditional means
 * sigma: length 2 vector of regime standard deviations
 * c_thresh: length 2 vector (c1, c2) where P(S_t = 1 | S_{t-1} = j) = Phi(c_j)
 * rho: length 2 vector of correlations Corr(eps_t, eta_t) in (-1, 1)
 * init_prob: length 2 vector of initial state probabilities
 */
SEXP hamilton_filter_endog_c(SEXP dep_sexp, SEXP cond_mean_sexp, SEXP sigma_sexp,
                             SEXP c_thresh_sexp, SEXP rho_sexp, SEXP init_prob_sexp) {
  if (!isReal(cond_mean_sexp) || !isMatrix(cond_mean_sexp)) {
    error("`cond_mean` must be a numeric matrix.");
  }
  const int nr = nrows(cond_mean_sexp);
  const int k = ncols(cond_mean_sexp);
  if (nr < 1 || k != 2) {
    error("`cond_mean` must be an nr x 2 numeric matrix.");
  }
  if (!isReal(dep_sexp) || xlength(dep_sexp) != (R_xlen_t)nr) {
    error("`dep` must be a numeric vector of length nr.");
  }
  if (!isReal(sigma_sexp) || xlength(sigma_sexp) != 2 ||
      !isReal(c_thresh_sexp) || xlength(c_thresh_sexp) != 2 ||
      !isReal(rho_sexp) || xlength(rho_sexp) != 2 ||
      !isReal(init_prob_sexp) || xlength(init_prob_sexp) != 2) {
    error("`sigma`, `c_thresh`, `rho`, and `init_prob` must have length 2.");
  }

  const double *dep = REAL(dep_sexp);
  const double *cm = REAL(cond_mean_sexp);
  const double *sigma = REAL(sigma_sexp);
  const double *c_th = REAL(c_thresh_sexp);
  const double *rho = REAL(rho_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  SEXP filt_sexp = PROTECT(allocMatrix(REALSXP, nr, 2));
  SEXP pred_sexp = PROTECT(allocMatrix(REALSXP, nr, 2));
  SEXP log_ft_sexp = PROTECT(allocVector(REALSXP, nr));
  double *filt = REAL(filt_sexp);
  double *pred = REAL(pred_sexp);
  double *log_ft_vec = REAL(log_ft_sexp);

  const double eps_prob = 1e-300;
  double P[4];
  P[0] = pnorm(c_th[0], 0.0, 1.0, 1, 0); /* P(1|1) */
  P[1] = 1.0 - P[0];                     /* P(2|1) */
  P[2] = pnorm(c_th[1], 0.0, 1.0, 1, 0); /* P(1|2) */
  P[3] = 1.0 - P[2];                     /* P(2|2) */

  double sd_cond[2];
  for (int i = 0; i < 2; ++i) {
    if (!R_FINITE(sigma[i]) || sigma[i] <= 0.0 ||
        !R_FINITE(rho[i]) || fabs(rho[i]) >= 0.999999) {
      SEXP ll_bad = PROTECT(ScalarReal(-(double)nr * 100.0));
      SEXP out = PROTECT(allocVector(VECSXP, 4));
      for (int t = 0; t < nr; ++t) {
        log_ft_vec[t] = -100.0;
        MAT(filt, t, 0, nr) = 0.5; MAT(filt, t, 1, nr) = 0.5;
        MAT(pred, t, 0, nr) = 0.5; MAT(pred, t, 1, nr) = 0.5;
      }
      SET_VECTOR_ELT(out, 0, ll_bad);
      SET_VECTOR_ELT(out, 1, filt_sexp);
      SET_VECTOR_ELT(out, 2, pred_sexp);
      SET_VECTOR_ELT(out, 3, log_ft_sexp);
      SEXP nms = PROTECT(allocVector(STRSXP, 4));
      SET_STRING_ELT(nms, 0, mkChar("ll"));
      SET_STRING_ELT(nms, 1, mkChar("filt_prob"));
      SET_STRING_ELT(nms, 2, mkChar("pred_prob"));
      SET_STRING_ELT(nms, 3, mkChar("log_ft"));
      setAttrib(out, R_NamesSymbol, nms);
      UNPROTECT(6);
      return out;
    }
    sd_cond[i] = sqrt(1.0 - rho[i] * rho[i]);
  }

  double ll = 0.0;
  int failed = 0;

  for (int t = 0; t < nr; ++t) {
    double prev_f[2];
    if (t == 0) {
      prev_f[0] = init_prob[0];
      prev_f[1] = init_prob[1];
      MAT(pred, 0, 0, nr) = init_prob[0];
      MAT(pred, 0, 1, nr) = init_prob[1];
    } else {
      prev_f[0] = MAT(filt, t - 1, 0, nr);
      prev_f[1] = MAT(filt, t - 1, 1, nr);
      MAT(pred, t, 0, nr) = P[0] * prev_f[0] + P[2] * prev_f[1];
      MAT(pred, t, 1, nr) = P[1] * prev_f[0] + P[3] * prev_f[1];
    }

    const double y = dep[t];
    if (ISNA(y)) {
      log_ft_vec[t] = 0.0;
      const double ps = MAT(pred, t, 0, nr) + MAT(pred, t, 1, nr);
      MAT(filt, t, 0, nr) = (ps > 0.0) ? (MAT(pred, t, 0, nr) / ps) : 0.5;
      MAT(filt, t, 1, nr) = (ps > 0.0) ? (MAT(pred, t, 1, nr) / ps) : 0.5;
      continue;
    }

    double lw[4]; /* index i + 2*j where i = S_t, j = S_{t-1} */
    double max_lw = R_NegInf;
    int has_nan = 0;
    for (int i = 0; i < 2; ++i) {
      const double e_i = (y - MAT(cm, t, i, nr)) / sigma[i];
      const double log_phi = dnorm(e_i, 0.0, 1.0, 1) - log(sigma[i]);
      for (int j = 0; j < 2; ++j) {
        const double pj = (prev_f[j] < eps_prob) ? eps_prob : prev_f[j];
        const double z = (i == 0)
          ? ((c_th[j] - rho[i] * e_i) / sd_cond[i])
          : ((-c_th[j] + rho[i] * e_i) / sd_cond[i]);
        const double log_pc = pnorm(z, 0.0, 1.0, 1, 1);
        const double val = log(pj) + log_phi + log_pc;
        lw[i + 2 * j] = val;
        if (ISNAN(val)) {
          has_nan = 1;
        } else if (val > max_lw) {
          max_lw = val;
        }
      }
    }

    if (has_nan || !R_FINITE(max_lw)) {
      ll = -(double)nr * 100.0;
      failed = 1;
      for (int tt = t; tt < nr; ++tt) {
        log_ft_vec[tt] = -100.0;
        MAT(filt, tt, 0, nr) = 0.5; MAT(filt, tt, 1, nr) = 0.5;
        if (tt > t || has_nan) {
          MAT(pred, tt, 0, nr) = 0.5; MAT(pred, tt, 1, nr) = 0.5;
        }
      }
      break;
    }

    double sum_e = 0.0;
    for (int q = 0; q < 4; ++q) {
      sum_e += exp(lw[q] - max_lw);
    }
    const double log_ft = max_lw + log(sum_e);
    log_ft_vec[t] = log_ft;
    ll += log_ft;

    /* Marginalize over S_{t-1} = j */
    MAT(filt, t, 0, nr) = exp(lw[0] - log_ft) + exp(lw[2] - log_ft);
    MAT(filt, t, 1, nr) = exp(lw[1] - log_ft) + exp(lw[3] - log_ft);
  }

  if (!failed && !R_FINITE(ll)) {
    ll = -(double)nr * 100.0;
  }

  SEXP ll_sexp = PROTECT(ScalarReal(ll));
  SEXP out = PROTECT(allocVector(VECSXP, 4));
  SET_VECTOR_ELT(out, 0, ll_sexp);
  SET_VECTOR_ELT(out, 1, filt_sexp);
  SET_VECTOR_ELT(out, 2, pred_sexp);
  SET_VECTOR_ELT(out, 3, log_ft_sexp);

  SEXP nms = PROTECT(allocVector(STRSXP, 4));
  SET_STRING_ELT(nms, 0, mkChar("ll"));
  SET_STRING_ELT(nms, 1, mkChar("filt_prob"));
  SET_STRING_ELT(nms, 2, mkChar("pred_prob"));
  SET_STRING_ELT(nms, 3, mkChar("log_ft"));
  setAttrib(out, R_NamesSymbol, nms);

  UNPROTECT(6);
  return out;
}

/*
 * Sparse O(T * k * D_max) Duration-Dependent Markov Switching (DDMS) filter and
 * exact backward Kim smoother (Durland & McCurdy, 1994, JBES).
 *
 * log_lik: nr x k matrix of state log-densities
 * p_stay: D_max x k matrix where p_stay[d, j] = P(S_t = j | S_{t-1} = j, D_{t-1} = d+1)
 * exit_w: k x k matrix of exit destination weights P(S_t = i | S_t != j, S_{t-1} = j)
 * init_prob: length k * D_max vector of initial expanded state probabilities
 * compute_smooth: logical scalar; if TRUE computes exact marginalized smoothed probs
 */
SEXP hamilton_filter_ddms_c(SEXP log_lik_sexp, SEXP p_stay_sexp, SEXP exit_w_sexp,
                            SEXP init_prob_sexp, SEXP compute_smooth_sexp) {
  if (!isReal(log_lik_sexp) || !isMatrix(log_lik_sexp)) {
    error("`log_lik` must be a numeric matrix.");
  }
  const int nr = nrows(log_lik_sexp);
  const int k = ncols(log_lik_sexp);
  if (nr < 1 || k < 2) {
    error("`log_lik` must have at least 1 row and 2 columns.");
  }
  if (!isReal(p_stay_sexp) || !isMatrix(p_stay_sexp) || ncols(p_stay_sexp) != k) {
    error("`p_stay` must be a D_max x k numeric matrix.");
  }
  const int D_max = nrows(p_stay_sexp);
  if (D_max < 1) {
    error("`p_stay` must have at least 1 row.");
  }
  if (!isReal(exit_w_sexp) || !isMatrix(exit_w_sexp) ||
      nrows(exit_w_sexp) != k || ncols(exit_w_sexp) != k) {
    error("`exit_w` must be a k x k numeric matrix.");
  }
  const int M = k * D_max;
  if (!isReal(init_prob_sexp) || xlength(init_prob_sexp) != (R_xlen_t)M) {
    error("`init_prob` must have length k * D_max.");
  }
  const int do_smooth = asLogical(compute_smooth_sexp);

  const double *log_lik = REAL(log_lik_sexp);
  const double *p_stay = REAL(p_stay_sexp);
  const double *exit_w = REAL(exit_w_sexp);
  const double *init_prob = REAL(init_prob_sexp);

  SEXP filt_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP pred_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP smooth_sexp = PROTECT(allocMatrix(REALSXP, nr, k));
  SEXP log_ft_sexp = PROTECT(allocVector(REALSXP, nr));

  double *filt = REAL(filt_sexp);
  double *pred = REAL(pred_sexp);
  double *smooth = REAL(smooth_sexp);
  double *log_ft_vec = REAL(log_ft_sexp);

  /* Store expanded filt/pred only when smoothing is requested */
  double *filt_exp = do_smooth
    ? (double *)R_alloc((size_t)nr * (size_t)M, sizeof(double))
    : (double *)R_alloc((size_t)M, sizeof(double));
  double *pred_exp = do_smooth
    ? (double *)R_alloc((size_t)nr * (size_t)M, sizeof(double))
    : (double *)R_alloc((size_t)M, sizeof(double));
  double *filt_prev = (double *)R_alloc((size_t)M, sizeof(double));
  double *lw = (double *)R_alloc((size_t)M, sizeof(double));
  double *exit_mass = (double *)R_alloc((size_t)k, sizeof(double));

  double ll = 0.0;
  const double eps_prob = 1e-300;
  int failed = 0;

  for (int t = 0; t < nr; ++t) {
    double *pe_t = do_smooth ? (pred_exp + (size_t)t * (size_t)M) : pred_exp;
    double *fe_t = do_smooth ? (filt_exp + (size_t)t * (size_t)M) : filt_exp;

    if (t == 0) {
      for (int m = 0; m < M; ++m) {
        pe_t[m] = (init_prob[m] < eps_prob) ? eps_prob : init_prob[m];
      }
    } else {
      /* Compute total exit probability mass leaving each regime j */
      for (int j = 0; j < k; ++j) {
        double em = 0.0;
        for (int d = 0; d < D_max; ++d) {
          em += (1.0 - MAT(p_stay, d, j, D_max)) * filt_prev[j * D_max + d];
        }
        exit_mass[j] = em;
      }
      for (int s = 0; s < k; ++s) {
        /* d = 0: switched into regime s from j != s */
        double p0 = 0.0;
        for (int j = 0; j < k; ++j) {
          if (j != s) p0 += MAT(exit_w, s, j, k) * exit_mass[j];
        }
        pe_t[s * D_max + 0] = (p0 < eps_prob) ? eps_prob : p0;
        if (D_max == 1) {
          double p_stay_0 = MAT(p_stay, 0, s, D_max) * filt_prev[s * D_max + 0];
          double ptot = p0 + p_stay_0;
          pe_t[s * D_max + 0] = (ptot < eps_prob) ? eps_prob : ptot;
        } else {
          for (int d = 1; d < D_max - 1; ++d) {
            double pd = MAT(p_stay, d - 1, s, D_max) * filt_prev[s * D_max + (d - 1)];
            pe_t[s * D_max + d] = (pd < eps_prob) ? eps_prob : pd;
          }
          double p_cap = MAT(p_stay, D_max - 2, s, D_max) * filt_prev[s * D_max + (D_max - 2)]
                       + MAT(p_stay, D_max - 1, s, D_max) * filt_prev[s * D_max + (D_max - 1)];
          pe_t[s * D_max + (D_max - 1)] = (p_cap < eps_prob) ? eps_prob : p_cap;
        }
      }
    }

    /* Marginalize predicted probabilities over duration */
    for (int s = 0; s < k; ++s) {
      double ps = 0.0;
      for (int d = 0; d < D_max; ++d) ps += pe_t[s * D_max + d];
      MAT(pred, t, s, nr) = ps;
    }

    int is_missing = 0;
    int has_nan = 0;
    for (int s = 0; s < k; ++s) {
      const double v = MAT(log_lik, t, s, nr);
      if (ISNA(v)) { is_missing = 1; break; }
      if (ISNAN(v)) has_nan = 1;
    }

    if (is_missing && !has_nan) {
      log_ft_vec[t] = 0.0;
      double sum_pe = 0.0;
      for (int m = 0; m < M; ++m) sum_pe += pe_t[m];
      for (int m = 0; m < M; ++m) {
        fe_t[m] = pe_t[m] / sum_pe;
        filt_prev[m] = fe_t[m];
      }
      for (int s = 0; s < k; ++s) {
        double fs = 0.0;
        for (int d = 0; d < D_max; ++d) fs += fe_t[s * D_max + d];
        MAT(filt, t, s, nr) = fs;
      }
      continue;
    }

    double max_lw = R_NegInf;
    for (int s = 0; s < k; ++s) {
      const double ll_s = MAT(log_lik, t, s, nr);
      for (int d = 0; d < D_max; ++d) {
        const int idx = s * D_max + d;
        const double val = log(pe_t[idx]) + ll_s;
        lw[idx] = val;
        if (ISNAN(val)) has_nan = 1;
        else if (val > max_lw) max_lw = val;
      }
    }

    if (has_nan || !R_FINITE(max_lw)) {
      ll = -(double)nr * 100.0;
      failed = 1;
      for (int tt = t; tt < nr; ++tt) {
        log_ft_vec[tt] = -100.0;
        for (int s = 0; s < k; ++s) {
          MAT(filt, tt, s, nr) = 1.0 / (double)k;
          if (tt > t || has_nan) MAT(pred, tt, s, nr) = 1.0 / (double)k;
          MAT(smooth, tt, s, nr) = 1.0 / (double)k;
        }
      }
      break;
    }

    double sum_e = 0.0;
    for (int m = 0; m < M; ++m) sum_e += exp(lw[m] - max_lw);
    const double log_ft = max_lw + log(sum_e);
    log_ft_vec[t] = log_ft;
    ll += log_ft;

    for (int s = 0; s < k; ++s) {
      double fs = 0.0;
      for (int d = 0; d < D_max; ++d) {
        const int idx = s * D_max + d;
        const double fv = exp(lw[idx] - log_ft);
        fe_t[idx] = fv;
        filt_prev[idx] = fv;
        fs += fv;
      }
      MAT(filt, t, s, nr) = fs;
    }
  }

  /* Exact O(T * k * D_max) backward Kim smoother over expanded states */
  if (do_smooth && !failed) {
    double *sm_next = (double *)R_alloc((size_t)M, sizeof(double));
    double *sm_cur = (double *)R_alloc((size_t)M, sizeof(double));
    double *ratio_enter = (double *)R_alloc((size_t)k, sizeof(double));

    const double *fe_last = filt_exp + (size_t)(nr - 1) * (size_t)M;
    for (int m = 0; m < M; ++m) sm_next[m] = fe_last[m];
    for (int s = 0; s < k; ++s) MAT(smooth, nr - 1, s, nr) = MAT(filt, nr - 1, s, nr);

    for (int t = nr - 2; t >= 0; --t) {
      const double *fe_t = filt_exp + (size_t)t * (size_t)M;
      const double *pe_next = pred_exp + (size_t)(t + 1) * (size_t)M;

      /* Precompute sm_next[i, 0] / pe_next[i, 0] for switching targets i */
      for (int i = 0; i < k; ++i) {
        const double denom = pe_next[i * D_max + 0];
        ratio_enter[i] = (denom > 0.0) ? (sm_next[i * D_max + 0] / denom) : 0.0;
      }

      double row_sum = 0.0;
      for (int j = 0; j < k; ++j) {
        double exit_term = 0.0;
        for (int i = 0; i < k; ++i) {
          if (i != j) exit_term += MAT(exit_w, i, j, k) * ratio_enter[i];
        }
        for (int d = 0; d < D_max; ++d) {
          const double ps = MAT(p_stay, d, j, D_max);
          const int d_next = (d + 1 < D_max) ? (d + 1) : (D_max - 1);
          const double denom_stay = pe_next[j * D_max + d_next];
          const double stay_term = (denom_stay > 0.0)
            ? (ps * sm_next[j * D_max + d_next] / denom_stay)
            : 0.0;
          const double acc = stay_term + (1.0 - ps) * exit_term;
          const double val = fe_t[j * D_max + d] * acc;
          sm_cur[j * D_max + d] = val;
          row_sum += val;
        }
      }

      if (row_sum > 0.0) {
        for (int m = 0; m < M; ++m) sm_cur[m] /= row_sum;
      } else {
        for (int m = 0; m < M; ++m) sm_cur[m] = fe_t[m];
      }

      for (int s = 0; s < k; ++s) {
        double ss = 0.0;
        for (int d = 0; d < D_max; ++d) {
          const double v = sm_cur[s * D_max + d];
          sm_next[s * D_max + d] = v;
          ss += v;
        }
        MAT(smooth, t, s, nr) = ss;
      }
    }
  } else if (!do_smooth) {
    for (int t = 0; t < nr; ++t) {
      for (int s = 0; s < k; ++s) MAT(smooth, t, s, nr) = NA_REAL;
    }
  }

  if (!failed && !R_FINITE(ll)) {
    ll = -(double)nr * 100.0;
  }

  SEXP ll_sexp = PROTECT(ScalarReal(ll));
  SEXP out = PROTECT(allocVector(VECSXP, 5));
  SET_VECTOR_ELT(out, 0, ll_sexp);
  SET_VECTOR_ELT(out, 1, filt_sexp);
  SET_VECTOR_ELT(out, 2, pred_sexp);
  SET_VECTOR_ELT(out, 3, smooth_sexp);
  SET_VECTOR_ELT(out, 4, log_ft_sexp);

  SEXP nms = PROTECT(allocVector(STRSXP, 5));
  SET_STRING_ELT(nms, 0, mkChar("ll"));
  SET_STRING_ELT(nms, 1, mkChar("filt_prob"));
  SET_STRING_ELT(nms, 2, mkChar("pred_prob"));
  SET_STRING_ELT(nms, 3, mkChar("smooth_prob"));
  SET_STRING_ELT(nms, 4, mkChar("log_ft"));
  setAttrib(out, R_NamesSymbol, nms);

  UNPROTECT(7);
  return out;
}

static const R_CallMethodDef CallEntries[] = {
  {"_markovswitch_hamilton_filter_c",          (DL_FUNC) &hamilton_filter_c,          3},
  {"_markovswitch_hamilton_filter_tvtp_c",     (DL_FUNC) &hamilton_filter_tvtp_c,     3},
  {"_markovswitch_hamilton_filter_sparse_c",   (DL_FUNC) &hamilton_filter_sparse_c,   6},
  {"_markovswitch_hamilton_filter_gas_c",      (DL_FUNC) &hamilton_filter_gas_c,      5},
  {"_markovswitch_hamilton_filter_endog_c",    (DL_FUNC) &hamilton_filter_endog_c,    6},
  {"_markovswitch_hamilton_filter_ddms_c",     (DL_FUNC) &hamilton_filter_ddms_c,     5},
  {"_markovswitch_kim_smoother_c",             (DL_FUNC) &kim_smoother_c,             3},
  {"_markovswitch_kim_smoother_tvtp_c",        (DL_FUNC) &kim_smoother_tvtp_c,        3},
  {"_markovswitch_kim_joint_sum_c",            (DL_FUNC) &kim_joint_sum_c,            4},
  {"_markovswitch_simulate_states_c",          (DL_FUNC) &simulate_states_c,          4},
  {"_markovswitch_mvn_log_density_c",          (DL_FUNC) &mvn_log_density_c,          2},
  {"_markovswitch_mvt_log_density_c",          (DL_FUNC) &mvt_log_density_c,          3},
  {"_markovswitch_viterbi_c",                  (DL_FUNC) &viterbi_c,                  3},
  {"_markovswitch_viterbi_tvtp_c",             (DL_FUNC) &viterbi_tvtp_c,             3},
  {"_markovswitch_univariate_log_densities_c", (DL_FUNC) &univariate_log_densities_c, 6},
  {NULL, NULL, 0}
};

void attribute_visible R_init_markovswitch(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
