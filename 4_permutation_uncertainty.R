########################################################################################
# Permutation uncertainty for the short list, with exact Shapley benchmarks.
########################################################################################
source("2_short_list_shapley.R", local = TRUE)

# Evaluate all prefixes of each random order. At each nested checkpoint, report
# the per-cause sample standard deviation and standard error of the mean.
short_permutation <- function(ci, log_m_base, seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  checkpoints <- c(100L, 1000L, 10000L)
  players <- length(ci)
  ci_matrix <- do.call(rbind, ci)
  baseline <- matrix(log_m_base, players + 1L, N_AGE, byrow = TRUE)
  prefix <- rbind(0, lower.tri(matrix(0, players, players), diag = TRUE) * 1)
  total <- sum_squares <- numeric(players)
  done <- 0L
  snapshots <- list()
  while (done < max(checkpoints)) {
    batch <- min(200L, max(checkpoints) - done)
    orders <- replicate(batch, sample.int(players))
    schedules <- lapply(seq_len(batch), function(b) {
      exp(baseline - prefix %*% ci_matrix[orders[, b], , drop = FALSE])
    })
    values <- matrix(life_expectancy_vec(do.call(rbind, schedules)), nrow = players + 1L)
    for (b in seq_len(batch)) {
      marginal <- numeric(players)
      marginal[orders[, b]] <- diff(values[, b])
      total <- total + marginal
      sum_squares <- sum_squares + marginal^2
      done <- done + 1L
      if (done %in% checkpoints) {
        est <- total / done
        sd <- sqrt(pmax(sum_squares / done - est^2, 0) * done / (done - 1))
        snapshots[[as.character(done)]] <- list(est = est, sd = sd, se = sd / sqrt(done))
      }
    }
  }
  snapshots
}

short_uncertainty_result <- function(rates, years, country, sex, t0, t1, tag) {
  ci <- cum_improvements(rates$m_all, rates$m_cause, years, t0, t1)
  ex <- exact_shapley(ci$ci, ci$log_m_base)
  # Preserve the published seed for every country, sex and estimation window.
  seed_base <- 20261024L
  seed <- if (tag == "USA_1979_2019") {
    seed_base + 99000L + sex
  } else {
    seed_base + 1000L * match(country, COUNTRIES) + 10L * sex + match(tag, c("fullwindow", "2001_2013"))
  }
  estimates <- short_permutation(ci$ci, ci$log_m_base, seed)
  do.call(rbind, lapply(names(estimates), function(checkpoint) {
    result <- estimates[[checkpoint]]
    lo <- result$est - 1.96 * result$se
    hi <- result$est + 1.96 * result$se
    data.frame(country, sex, sex_label = unname(SEX_LABELS[sex]), t0, t1,
               B = as.integer(checkpoint), cause = causes, exact = ex$phi, delta_e0 = ex$delta_e0,
               mc_est = result$est, mc_sd = result$sd, mc_se = result$se, ci_lo = lo, ci_hi = hi,
               covered = ex$phi >= lo & ex$phi <= hi, eff_err = abs(sum(result$est) - ex$delta_e0),
               row.names = NULL)
  }))
}

run_short_uncertainty <- function() {
  tags <- c("fullwindow", "2001_2013", "USA_1979_2019")
  filenames <- sprintf("shapley_mc_uncertainty_%s.csv", tags)
  run_short_windows(short_uncertainty_result, setNames(filenames, tags))
}

if (sys.nframe() == 0L) run_short_uncertainty()
