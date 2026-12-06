# Step 2 — Structural Processing
#
# Functions:
#   process() — aggregate patient-day -> facility-day (memory or DuckDB backend)

#' Aggregate patient-day data to facility-day level
#'
#' Collapses individual patient records into facility-day summaries (total
#' cases, mean exposure, maximum of the binary modifier) that the analysis
#' model operates on.
#' Supports two backends:
#'
#' - `"memory"` — loads data into R and uses `aggregate()`. Suitable for
#'   small/medium datasets.
#' - `"duckdb"` — streams directly from Parquet using DuckDB predicate
#'   pushdown. Never loads the full dataset into RAM. Use for 800M-row
#'   real data.
#'
#' @param data A `data.frame` of patient-day records. Required when
#'   `backend = "memory"`.
#' @param parquet_dir Path to Hive-partitioned Parquet directory. Required
#'   when `backend = "duckdb"`.
#' @param state State to process (required when `backend = "duckdb"`).
#' @param backend `"memory"` (default) or `"duckdb"`.
#' @param n_lags Number of lags (used in DuckDB UNION ALL query, default 8).
#' @param facility_var Facility ID column (default `"facility_id"`).
#' @param date_var Date column (default `"date"`).
#' @param outcome_var Case count column (default `"outcome"`).
#' @param exposure_var Continuous exposure column (default `"pm25"`).
#' @param modifier_var Binary time-varying modifier column (default `"ehe"`).
#' @param verbose Print progress (default TRUE).
#'
#' @return A `data.frame` with columns: facility, date, n_cases, exposure,
#'   modifier.
#'
#' @examples
#' df      <- simulate_patient_day(n_rows = 500, verbose = FALSE)
#' fac_day <- process(data = df, verbose = FALSE)
#' colnames(fac_day)
#'
#' @export
process <- function(data         = NULL,
                    parquet_dir  = NULL,
                    state        = NULL,
                    backend      = "memory",
                    n_lags       = 8L,
                    facility_var = "facility_id",
                    date_var     = "date",
                    outcome_var  = "outcome",
                    exposure_var = "pm25",
                    modifier_var = "ehe",
                    verbose      = TRUE) {

  if (backend == "memory") {
    .process_memory(data, facility_var, date_var, outcome_var,
                    exposure_var, modifier_var, verbose)
  } else if (backend == "duckdb") {
    .process_duckdb(parquet_dir, state, n_lags,
                    facility_var, date_var, outcome_var,
                    exposure_var, modifier_var, verbose)
  } else {
    stop("backend must be 'memory' or 'duckdb'")
  }
}


# ── Internal backends ─────────────────────────────────────────────────────────

.process_memory <- function(data, facility_var, date_var, outcome_var,
                             exposure_var, modifier_var, verbose) {
  if (verbose) message("[process] Aggregating patient-day -> facility-day (memory)...")
  t0 <- proc.time()["elapsed"]

  data[[date_var]] <- as.Date(data[[date_var]])

  keys     <- paste(data[[facility_var]], data[[date_var]], sep = "__")
  fac_day  <- data.frame(
    facility = tapply(data[[facility_var]], keys, `[`, 1),
    date     = as.Date(tapply(as.character(data[[date_var]]), keys, `[`, 1)),
    n_cases  = tapply(data[[outcome_var]], keys, sum),
    exposure = tapply(data[[exposure_var]], keys, mean),
    modifier = tapply(data[[modifier_var]], keys, max),
    stringsAsFactors = FALSE,
    row.names = NULL
  )

  elapsed <- proc.time()["elapsed"] - t0
  if (verbose)
    message(sprintf("[process] %s facility-days, %s cases  [%.2fs]",
                    format(nrow(fac_day), big.mark = ","),
                    format(sum(fac_day$n_cases), big.mark = ","),
                    elapsed))
  fac_day
}


.process_duckdb <- function(parquet_dir, state, n_lags,
                             facility_var, date_var, outcome_var,
                             exposure_var, modifier_var, verbose) {
  if (verbose)
    message(sprintf("[process] Aggregating state=%s via DuckDB...", state))
  t0 <- proc.time()["elapsed"]

  pattern <- file.path(parquet_dir, paste0("state=", state), "*.parquet")
  lag_sql <- paste(
    sapply(seq(0, n_lags - 1), function(l)
      sprintf("SELECT %s AS facility,
                      DATE_ADD(CAST(%s AS DATE), INTERVAL %d DAY) AS date,
                      %s AS n_cases, %s AS exposure, %s AS modifier
               FROM read_parquet('%s')",
              facility_var, date_var, l,
              outcome_var, exposure_var, modifier_var, pattern)),
    collapse = "\nUNION ALL\n"
  )
  sql <- sprintf(
    "SELECT facility, date,
            SUM(n_cases) AS n_cases,
            AVG(exposure) AS exposure,
            MAX(modifier) AS modifier
     FROM (%s)
     GROUP BY facility, date", lag_sql)

  con     <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  fac_day <- DBI::dbGetQuery(con, sql)
  fac_day$date <- as.Date(fac_day$date)

  elapsed <- proc.time()["elapsed"] - t0
  if (verbose)
    message(sprintf("[process] %s facility-days  [%.2fs]",
                    format(nrow(fac_day), big.mark = ","), elapsed))
  fac_day
}
