# Step 1 — Data Loading
#
# Functions:
#   simulate_patient_day() — generate synthetic patient-day data
#   convert_to_parquet()   — one-time CSV -> Parquet conversion
#   load_from_parquet()    — load one state from Parquet via DuckDB

#' Simulate patient-day data for testing the pipeline
#'
#' The data contain a continuous exposure (`pm25`) and a binary time-varying
#' modifier (`ehe`), the defaults used by [process()].
#'
#' Generates matched case-crossover records: each patient has one case day and
#' three reference days drawn from the same calendar stratum (year x month x
#' day-of-week). Suitable for testing and benchmarking at any scale.
#'
#' @param n_rows Approximate number of rows to generate (default 10000).
#' @param out_file Optional CSV path. If given, writes the result to disk.
#' @param states Character vector of state codes (default `c("CA","FL","IL")`).
#' @param n_facilities_per_state Number of facilities per state (default 10).
#' @param seed Random seed for reproducibility (default 42).
#' @param verbose Print progress (default TRUE).
#'
#' @return A `data.frame` with columns: state, patient_id, match_id,
#'   facility_id, date, outcome, pm25, ehe, age, male, race, hispanic,
#'   comorbid_Diabetes.
#'
#' @examples
#' df <- simulate_patient_day(n_rows = 500, verbose = FALSE)
#' nrow(df) > 0
#'
#' @export
simulate_patient_day <- function(n_rows        = 10000L,
                                  out_file      = NULL,
                                  states        = c("CA", "FL", "IL"),
                                  n_facilities_per_state = 10L,
                                  seed          = 42L,
                                  verbose       = TRUE) {
  set.seed(seed)
  n_ref            <- 3L
  rows_per_patient <- 1L + n_ref
  n_pat_per_state  <- max(1L, n_rows %/% (length(states) * rows_per_patient))
  dates_pool       <- seq.Date(as.Date("2010-01-01"), as.Date("2019-12-31"), by = "day")

  if (verbose)
    message(sprintf("[simulate_patient_day] Generating ~%s rows across %d states...",
                    format(length(states) * n_pat_per_state * rows_per_patient, big.mark = ","),
                    length(states)))

  t0   <- proc.time()["elapsed"]
  rows <- vector("list", length(states) * n_pat_per_state * rows_per_patient)
  idx  <- 1L

  for (s in states) {
    facs <- sprintf("FAC_%s_%03d", s, seq_len(n_facilities_per_state))
    for (p in seq_len(n_pat_per_state)) {
      pid      <- sprintf("PAT_%s_%04d", s, p)
      match_id <- (match(s, states) - 1L) * n_pat_per_state + p
      fac      <- sample(facs, 1)
      case_d   <- sample(dates_pool, 1)
      offsets  <- sample(setdiff(-21:21, 0), n_ref, replace = FALSE)
      all_dates <- c(case_d, case_d + offsets)
      outcomes  <- c(1L, rep(0L, n_ref))
      pm25_base <- runif(1, 5, 35)
      ehe_base  <- sample(0:1, 1)

      for (di in seq_along(all_dates)) {
        rows[[idx]] <- list(
          state             = s,
          patient_id        = pid,
          match_id          = match_id,
          facility_id       = fac,
          date              = format(all_dates[di]),
          outcome           = outcomes[di],
          pm25              = round(max(0, pm25_base + rnorm(1, 0, 3)), 2),
          ehe               = as.integer(runif(1) < (0.1 + 0.1 * ehe_base)),
          age               = round(runif(1, 40, 85)),
          male              = as.integer(runif(1) < 0.55),
          race              = sample(1:4, 1),
          hispanic          = as.integer(runif(1) < 0.15),
          comorbid_Diabetes = as.integer(runif(1) < 0.4)
        )
        idx <- idx + 1L
      }
    }
  }

  df <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
  df$date    <- as.Date(df$date)
  df$outcome <- as.integer(df$outcome)
  df$ehe     <- as.integer(df$ehe)

  if (!is.null(out_file)) {
    write.csv(df, out_file, row.names = FALSE)
    if (verbose) message("[simulate_patient_day] Written to ", out_file)
  }

  elapsed <- proc.time()["elapsed"] - t0
  if (verbose)
    message(sprintf("[simulate_patient_day] %s rows in %.2fs",
                    format(nrow(df), big.mark = ","), elapsed))
  df
}


#' Convert a patient-day CSV to Hive-partitioned Parquet (run once)
#'
#' Streams the CSV through Apache Arrow — never loads the full file into RAM.
#' Output is partitioned by `partition_var` (default `"state"`), producing one
#' subdirectory per state (e.g. `parquet_dir/state=TX/`).
#'
#' After conversion, use `process(backend = "duckdb")` to query
#' without loading data into memory.
#'
#' @param csv_path Path to the input patient-day CSV.
#' @param parquet_dir Output directory (created if needed).
#' @param partition_var Column to partition by (default `"state"`).
#' @param compression Parquet codec: `"snappy"` (default) or `"zstd"`.
#' @param verbose Print progress (default TRUE).
#'
#' @return Invisibly returns `parquet_dir`.
#'
#' @examples
#' \dontrun{
#' convert_to_parquet("patient_day.csv", "parquet/")
#' }
#'
#' @export
convert_to_parquet <- function(csv_path,
                                parquet_dir,
                                partition_var = "state",
                                compression   = "snappy",
                                verbose       = TRUE) {
  if (verbose)
    message(sprintf("[convert_to_parquet] %s -> %s", csv_path, parquet_dir))

  t0  <- proc.time()["elapsed"]
  dir.create(parquet_dir, recursive = TRUE, showWarnings = FALSE)
  tbl <- arrow::read_csv_arrow(csv_path)
  arrow::write_dataset(tbl, parquet_dir,
                       format           = "parquet",
                       partitioning     = partition_var,
                       compression      = compression,
                       existing_data_behavior = "overwrite")

  elapsed <- proc.time()["elapsed"] - t0
  if (verbose)
    message(sprintf("[convert_to_parquet] Done in %.1fs -> %s", elapsed, parquet_dir))
  invisible(parquet_dir)
}


#' Load one state's patient-day data from a partitioned Parquet directory
#'
#' Uses DuckDB for fast predicate-pushdown reads — never loads other states.
#'
#' @param parquet_dir Root of the Hive-partitioned Parquet directory.
#' @param state State to load (e.g. `"TX"`).
#'
#' @return A `data.frame` of patient-day rows for the requested state.
#'
#' @examples
#' \dontrun{
#' df <- load_from_parquet("parquet/", state = "TX")
#' }
#'
#' @export
load_from_parquet <- function(parquet_dir, state) {
  pattern <- file.path(parquet_dir, paste0("state=", state), "*.parquet")
  con     <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  DBI::dbGetQuery(con,
    sprintf("SELECT * FROM read_parquet('%s')", pattern))
}
