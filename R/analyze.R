# Step 3 — Analysis (main function)
#
# Functions:
#   analyze()        — full analysis on a single state's facility-day data
#   run_all_states() — loop over all states, write per-state results

#' Fit the distributed-lag interaction model and test for interaction
#'
#' Takes facility-day data (output of [process()]) and fits the diagonal
#' interaction model using a fast Newton-Raphson conditional Poisson solver.
#' Computes cluster-robust sandwich standard errors (Lin & Wei 1989) and
#' returns the primary Cauchy(Sp) p-value.
#'
#' **Model:**
#' ```
#' log E[Y|s] = alpha_s
#'     + sum_l beta_l  * X_{f,t-l}
#'     + sum_l delta_l * Z_{f,t-l}
#'     + sum_l gamma_l * X_{f,t-l} * Z_{f,t-l}
#' ```
#' X is the continuous exposure and Z the binary time-varying modifier.
#' H0: gamma = 0 (no exposure-by-modifier interaction at any lag).
#'
#' Mathematically identical to conditional logistic regression when each
#' stratum has exactly one case (Armstrong et al. 2014). Verified:
#' 600/600 comparisons pass, max difference = 2.83e-11.
#'
#' @param facility_day A `data.frame` from [process()] with columns:
#'   facility, date, n_cases, exposure, modifier.
#' @param facility_var Facility ID column (default `"facility"`).
#' @param date_var Date column (default `"date"`).
#' @param case_var Case count column (default `"n_cases"`).
#' @param exposure_var Continuous exposure column (default `"exposure"`).
#' @param modifier_var Binary modifier column (default `"modifier"`).
#' @param n_lags Number of distributed lags (default 8).
#' @param spline_df Degrees of freedom for lag spline reduction (default 3).
#' @param run_cbp Run Circular Block Permutation test (default FALSE).
#'   Adds ~7 min per state. Not needed at large n.
#' @param n_perm_cbp CBP permutation count (default 499).
#' @param alpha Significance threshold for display (default 0.05).
#' @param verbose Print progress (default TRUE).
#'
#' @return A named list with:
#'   \describe{
#'     \item{p_recommended}{Primary p-value: CBP if run, else Cauchy(Sp).}
#'     \item{p_cauchy_sw}{Cauchy combination of Wald + cumulative z.}
#'     \item{p_wald_sw}{Spline Wald test p-value (sandwich SE).}
#'     \item{p_cbp}{CBP p-value (NULL if not run).}
#'     \item{cum_gamma}{Mean interaction coefficient across lags.}
#'     \item{z_mu}{Cumulative z statistic.}
#'     \item{coef_table}{data.frame of lag-specific coefficients.}
#'     \item{n_facilities}{Number of facilities.}
#'     \item{n_strata}{Number of informative strata.}
#'     \item{elapsed}{Seconds elapsed.}
#'   }
#'
#' @references
#' Armstrong, B. et al. (2014). *BMC Medical Research Methodology*, 14, 122.
#'
#' Lin, D.Y. and Wei, L.J. (1989). *JASA*, 84(408), 1074-1078.
#'
#' Liu, Y. and Xie, J. (2020). *JASA*, 115(529), 393-402.
#'
#' @examples
#' df      <- simulate_patient_day(n_rows = 20000, verbose = FALSE)
#' fac_day <- process(data = df, verbose = FALSE)
#' result  <- analyze(fac_day, n_lags = 4L, verbose = FALSE)
#' result$p_recommended
#'
#' @export
analyze <- function(facility_day,
                    facility_var = "facility",
                    date_var     = "date",
                    case_var     = "n_cases",
                    exposure_var = "exposure",
                    modifier_var = "modifier",
                    n_lags       = 8L,
                    spline_df    = 3L,
                    run_cbp      = FALSE,
                    n_perm_cbp   = 499L,
                    alpha        = 0.05,
                    verbose      = TRUE) {

  t0 <- proc.time()["elapsed"]
  data <- facility_day
  data[[date_var]] <- as.Date(data[[date_var]])
  n_facilities <- length(unique(data[[facility_var]]))

  if (verbose)
    message(sprintf("  Facilities: %d | Total cases: %s",
                    n_facilities,
                    format(sum(data[[case_var]]), big.mark = ",")))

  # ── Prepare lag matrices + strata ────────────────────────────────────────
  prep <- .pois_prepare(data, facility_var, date_var, case_var,
                        exposure_var, modifier_var, n_lags)
  d    <- prep$data

  x_cols  <- paste0("x_lag", 0:(n_lags - 1))
  z_cols <- paste0("z_lag",  0:(n_lags - 1))
  x_mat   <- as.matrix(d[, x_cols])
  z_mat  <- as.matrix(d[, z_cols])
  X        <- cbind(x_mat, z_mat, x_mat * z_mat)
  y        <- d$outcome
  g        <- d$.stratum
  Y_tot    <- as.vector(rowsum(y, g))

  # ── Fit via Newton-Raphson ───────────────────────────────────────────────
  fit <- .cp_newton(X, g, y, Y_tot)
  if (!fit$converged) stop("analyze: Newton-Raphson failed to converge.")
  theta <- fit$theta;  V_model <- fit$V;  scores <- fit$scores

  # ── Sandwich variance (Lin & Wei 1989) ───────────────────────────────────
  fac_id <- d$.facility
  n_fac  <- length(unique(fac_id))
  p      <- ncol(X)
  M      <- matrix(0, p, p)
  for (f in unique(fac_id)) {
    Si <- colSums(scores[fac_id == f, , drop = FALSE])
    M  <- M + outer(Si, Si)
  }
  V_sw <- V_model %*% M %*% V_model

  # ── Spline Wald test on gamma (interaction coefficients) ─────────────────
  gamma_idx  <- seq(2 * n_lags + 1, 3 * n_lags)
  coef_gamma <- theta[gamma_idx]
  V_gamma    <- V_sw[gamma_idx, gamma_idx]

  B         <- .ns_basis(0:(n_lags - 1), spline_df)
  BtB_inv   <- solve(t(B) %*% B)
  theta_hat <- BtB_inv %*% t(B) %*% coef_gamma
  V_theta   <- BtB_inv %*% t(B) %*% V_gamma %*% B %*% BtB_inv
  W_sp      <- as.numeric(t(theta_hat) %*% solve(V_theta) %*% theta_hat)
  p_wald_sw <- pchisq(W_sp, df = spline_df, lower.tail = FALSE)

  # ── Cumulative z_mu ──────────────────────────────────────────────────────
  cum_gamma <- mean(coef_gamma)
  w_vec     <- rep(1 / n_lags, n_lags)
  var_cum   <- max(as.numeric(t(w_vec) %*% V_gamma %*% w_vec), 1e-15)
  z_mu      <- cum_gamma / sqrt(var_cum)
  p_cum     <- 2 * pnorm(abs(z_mu), lower.tail = FALSE)

  # ── Cauchy combination ───────────────────────────────────────────────────
  p_cauchy_sw <- .cauchy_combine(c(p_wald_sw, p_cum))

  if (verbose)
    message(sprintf("  p_wald_sw=%.4f | p_cauchy_sw=%.4f | cum_gamma=%.4f",
                    p_wald_sw, p_cauchy_sw, cum_gamma))

  # ── Optional CBP ─────────────────────────────────────────────────────────
  p_cbp <- NULL
  if (run_cbp) {
    p_cbp <- .cbp_test(data, theta, V_sw, facility_var, date_var, case_var,
                       exposure_var, modifier_var, n_lags, spline_df, n_perm_cbp, verbose)
  }

  p_recommended <- if (!is.null(p_cbp)) p_cbp else p_cauchy_sw
  elapsed <- proc.time()["elapsed"] - t0

  if (verbose) {
    star <- if (p_recommended < alpha) " *" else ""
    message(sprintf("  p_recommended=%.4f%s  [%.1fs]",
                    p_recommended, star, elapsed))
  }

  se_sw      <- sqrt(pmax(0, diag(V_sw)))
  coef_table <- data.frame(
    lag       = 0:(n_lags - 1),
    beta_exposure = theta[seq_len(n_lags)],
    beta_modifier = theta[seq(n_lags + 1, 2 * n_lags)],
    gamma     = coef_gamma,
    se_gamma  = se_sw[gamma_idx],
    row.names = NULL
  )

  list(
    p_recommended = unname(p_recommended),
    p_cauchy_sw   = unname(p_cauchy_sw),
    p_wald_sw     = unname(p_wald_sw),
    p_cbp         = if (is.null(p_cbp)) NA_real_ else unname(p_cbp),
    cum_gamma     = unname(cum_gamma),
    z_mu          = unname(z_mu),
    coef_table    = coef_table,
    n_facilities  = unname(n_facilities),
    n_strata      = unname(max(g) + 1L),
    elapsed       = unname(elapsed)
  )
}


#' Run the full pipeline for all states
#'
#' Loops over each state, calls [process()] then [analyze()], and writes
#' per-state CSV results to `out_dir`.
#'
#' @param parquet_dir Parquet directory. Required when `backend = "duckdb"`.
#' @param data Patient-day `data.frame`. Required when `backend = "memory"`.
#' @param out_dir Output directory for CSV results (default `"results"`).
#' @param states Character vector of states. Inferred from data/Parquet if NULL.
#' @param backend `"memory"` (default) or `"duckdb"`.
#' @param n_lags Number of distributed lags (default 8).
#' @param spline_df Spline degrees of freedom (default 3).
#' @param run_cbp Run CBP per state (default FALSE).
#' @param n_perm_cbp CBP permutations (default 499).
#' @param alpha Significance threshold (default 0.05).
#' @param verbose Print progress (default TRUE).
#'
#' @return A `data.frame` with one row per state.
#'
#' @examples
#' df      <- simulate_patient_day(n_rows = 60000, verbose = FALSE)
#' summary <- run_all_states(data = df, backend = "memory", n_lags = 4L,
#'                           out_dir = tempdir(), verbose = FALSE)
#' summary$p_recommended
#'
#' @export
run_all_states <- function(parquet_dir = NULL,
                            data        = NULL,
                            out_dir     = "results",
                            states      = NULL,
                            backend     = "memory",
                            n_lags      = 8L,
                            spline_df   = 3L,
                            run_cbp     = FALSE,
                            n_perm_cbp  = 499L,
                            alpha       = 0.05,
                            verbose     = TRUE) {

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  t0 <- proc.time()["elapsed"]

  if (is.null(states)) {
    if (backend == "duckdb") {
      dirs   <- list.dirs(parquet_dir, recursive = FALSE, full.names = FALSE)
      states <- sub("^state=", "", dirs[grepl("^state=", dirs)])
    } else if (!is.null(data) && "state" %in% colnames(data)) {
      states <- sort(unique(data$state))
    } else {
      states <- "ALL"
    }
  }

  if (verbose)
    message(sprintf("[run_all_states] %d states | backend=%s", length(states), backend))

  rows <- vector("list", length(states))

  for (i in seq_along(states)) {
    state <- states[i]
    if (verbose) message(sprintf("\n[%d/%d] %s", i, length(states), state))

    row <- tryCatch({
      fac_day <- if (backend == "duckdb") {
        process(parquet_dir = parquet_dir, state = state,
                backend = "duckdb", n_lags = n_lags, verbose = verbose)
      } else {
        sd <- if (state == "ALL") data else data[data$state == state, ]
        process(data = sd, backend = "memory", verbose = verbose)
      }
      res <- analyze(fac_day, n_lags = n_lags, spline_df = spline_df,
                     run_cbp = run_cbp, n_perm_cbp = n_perm_cbp,
                     alpha = alpha, verbose = verbose)
      c(list(state = state), res[setdiff(names(res), "coef_table")])
    }, error = function(e) {
      if (verbose) message("  ERROR: ", conditionMessage(e))
      list(state = state)
    })

    rows[[i]] <- row
    write.csv(as.data.frame(row),
              file.path(out_dir, paste0("results_", state, ".csv")),
              row.names = FALSE)
  }

  summary <- do.call(rbind, lapply(rows, function(r) {
    r[sapply(r, is.null)] <- NA
    r_scalar <- r[sapply(r, function(x) length(x) == 1)]
    r_scalar <- lapply(r_scalar, function(x) { names(x) <- NULL; x })
    as.data.frame(r_scalar, stringsAsFactors = FALSE)
  }))
  write.csv(summary, file.path(out_dir, "results_all_states.csv"), row.names = FALSE)

  elapsed <- proc.time()["elapsed"] - t0
  if (verbose) {
    n_sig <- sum(summary$p_recommended < alpha, na.rm = TRUE)
    message(sprintf("\n[run_all_states] Done: %d states | %d significant | %.1fs",
                    length(states), n_sig, elapsed))
  }
  summary
}


# ══════════════════════════════════════════════════════════════════════════════
# Internal helpers
# ══════════════════════════════════════════════════════════════════════════════

.pois_prepare <- function(data, facility_var, date_var, case_var,
                           exposure_var, modifier_var, n_lags) {
  data[[date_var]] <- as.Date(data[[date_var]])
  data <- data[order(data[[facility_var]], data[[date_var]]), ]

  fac <- as.character(data[[facility_var]])
  y   <- as.numeric(data[[case_var]])
  x   <- as.numeric(data[[exposure_var]])
  z   <- as.integer(data[[modifier_var]])
  dt  <- data[[date_var]]

  fac_codes   <- as.integer(factor(fac, levels = unique(fac))) - 1L
  n           <- nrow(data)
  x_lag    <- matrix(NA_real_, n, n_lags)
  z_lag     <- matrix(NA_integer_, n, n_lags)
  day_within  <- integer(n)

  fac_starts <- c(1L, which(diff(fac_codes) != 0) + 1L)
  fac_ends   <- c(fac_starts[-1] - 1L, n)

  for (k in seq_along(fac_starts)) {
    idx <- fac_starts[k]:fac_ends[k]
    n_f <- length(idx)
    day_within[idx] <- seq(0L, n_f - 1L)
    for (l in seq(0, n_lags - 1)) {
      if (l < n_f) {
        tgt <- idx[(l + 1):n_f]
        src <- idx[1:(n_f - l)]
        x_lag[tgt, l + 1] <- x[src]
        z_lag[tgt, l + 1] <- z[src]
      }
    }
  }

  keep <- day_within >= n_lags - 1L
  x_cols  <- paste0("x_lag", 0:(n_lags - 1))
  z_cols <- paste0("z_lag",  0:(n_lags - 1))

  yr <- as.integer(format(dt, "%Y"))
  mo <- as.integer(format(dt, "%m"))
  dw <- as.integer(format(dt, "%u"))
  strata_str <- paste(fac, yr, sprintf("%02d", mo), dw, sep = "_")

  out <- data.frame(
    .facility = fac_codes[keep],
    outcome   = y[keep],
    stringsAsFactors = FALSE
  )
  for (i in seq_len(n_lags)) {
    out[[x_cols[i]]]  <- x_lag[keep, i]
    out[[z_cols[i]]] <- z_lag[keep, i]
  }

  sc          <- as.integer(factor(strata_str[keep])) - 1L
  Y_per_s     <- tapply(out$outcome, sc, sum)
  n_per_s     <- tabulate(sc + 1L)
  informative <- (Y_per_s > 0) & (n_per_s > 1)
  keep2       <- informative[sc + 1L]
  out         <- out[keep2, ]
  if (nrow(out) == 0) stop("No informative strata after filtering.")
  out$.stratum <- as.integer(factor(sc[keep2])) - 1L
  list(data = out)
}


.cp_newton <- function(X, g, y, Y_tot, maxit = 100L, tol = 1e-9) {
  n <- nrow(X); p <- ncol(X)
  Xy <- drop(crossprod(X, y))
  theta <- numeric(p)

  .eval <- function(th) {
    eta <- drop(X %*% th); eta <- eta - max(eta)
    w0  <- exp(eta)
    Sg  <- as.vector(rowsum(w0, g))
    if (any(!is.finite(Sg)) || any(Sg <= 0)) return(NULL)
    pvec <- w0 / Sg[g + 1L]
    ll   <- sum(y * eta) - sum(Y_tot * log(Sg))
    if (!is.finite(ll)) return(NULL)
    wt     <- Y_tot[g + 1L] * pvec
    grad   <- Xy - drop(crossprod(X, wt))
    WX     <- pvec * X
    M_     <- rowsum(WX, g)
    sqY    <- sqrt(Y_tot)
    info   <- crossprod(X, wt * X) - crossprod(sqY * M_)
    scores <- X * (y - wt)
    list(ll = ll, grad = grad, info = info, scores = scores)
  }

  cur <- .eval(theta)
  if (is.null(cur)) return(list(converged = FALSE))

  for (iter in seq_len(maxit)) {
    step <- tryCatch(solve(cur$info, cur$grad), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    lam <- 1; cand <- NULL
    for (j in seq_len(31)) {
      tmp <- .eval(theta + lam * step)
      if (!is.null(tmp) && tmp$ll >= cur$ll - 1e-12) { cand <- tmp; break }
      lam <- lam / 2
    }
    if (is.null(cand)) break
    ll_change <- cand$ll - cur$ll
    theta     <- theta + lam * step
    cur       <- cand
    if (ll_change < tol * (abs(cur$ll) + tol)) break
  }

  V <- tryCatch(solve(cur$info), error = function(e) NULL)
  if (is.null(V)) return(list(converged = FALSE))
  list(converged = TRUE, theta = theta, V = V, scores = cur$scores)
}


.ns_basis <- function(x, df) {
  splines::ns(x, df = df)
}


.cauchy_combine <- function(pvals, weights = NULL) {
  pvals <- pvals[is.finite(pvals)]
  if (length(pvals) == 0) return(NA_real_)
  w <- if (is.null(weights)) rep(1 / length(pvals), length(pvals)) else weights / sum(weights)
  T_stat <- sum(w * tan((0.5 - pvals) * pi))
  0.5 - atan(T_stat) / pi
}


.cbp_test <- function(data, theta_obs, V_sw_obs, facility_var, date_var,
                       case_var, exposure_var, modifier_var, n_lags, spline_df,
                       n_perm, verbose) {
  .stat <- function(th, V) {
    gi  <- seq(2 * n_lags + 1, 3 * n_lags)
    cg  <- th[gi]; Vg <- V[gi, gi]
    B   <- .ns_basis(0:(n_lags - 1), spline_df)
    Bi  <- solve(t(B) %*% B)
    tht <- Bi %*% t(B) %*% cg
    Vt  <- Bi %*% t(B) %*% Vg %*% B %*% Bi
    tryCatch(as.numeric(t(tht) %*% solve(Vt) %*% tht), error = function(e) NA)
  }

  T_obs  <- .stat(theta_obs, V_sw_obs)
  facs   <- unique(data[[facility_var]])
  exceed <- 0L; done <- 0L
  set.seed(0)

  for (b in seq_len(n_perm)) {
    dp <- data
    for (fac in facs) {
      idx   <- dp[[facility_var]] == fac
      shift <- sample(sum(idx), 1)
      dp[idx, exposure_var] <- c(tail(data[idx, exposure_var], -shift),
                              head(data[idx, exposure_var],  shift))
      dp[idx, modifier_var]  <- c(tail(data[idx, modifier_var],  -shift),
                              head(data[idx, modifier_var],   shift))
    }
    res <- tryCatch({
      prep <- .pois_prepare(dp, facility_var, date_var, case_var,
                            exposure_var, modifier_var, n_lags)
      d2   <- prep$data
      x_   <- as.matrix(d2[, paste0("x_lag", 0:(n_lags-1))])
      z_   <- as.matrix(d2[, paste0("z_lag",  0:(n_lags-1))])
      X2   <- cbind(x_, z_, x_ * z_)
      y2   <- d2$outcome; g2 <- d2$.stratum
      Y2   <- as.vector(rowsum(y2, g2))
      f2   <- .cp_newton(X2, g2, y2, Y2)
      if (!f2$converged) return(NULL)
      fid  <- d2$.facility
      M2   <- matrix(0, ncol(X2), ncol(X2))
      for (f in unique(fid)) { Si <- colSums(f2$scores[fid == f,, drop=FALSE]); M2 <- M2 + outer(Si,Si) }
      V2   <- f2$V %*% M2 %*% f2$V
      list(theta = f2$theta, V = V2)
    }, error = function(e) NULL)

    if (is.null(res)) next
    done   <- done + 1L
    T_p    <- .stat(res$theta, res$V)
    if (is.finite(T_p) && T_p >= T_obs) exceed <- exceed + 1L
    if (done >= 49L && exceed >= 10L) {
      if (verbose) message(sprintf("  CBP early stop: b=%d, exceed=%d", done, exceed))
      break
    }
  }
  p <- if (done > 0) (exceed + 1) / (done + 1) else NA_real_
  if (verbose) message(sprintf("  CBP: p=%.4f (%d/%d exceedances)", p, exceed, done))
  p
}
