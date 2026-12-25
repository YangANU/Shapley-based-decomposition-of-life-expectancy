########################################################################################
# Appendix B. Compare a 16-player game on regrouped inputs with a 56-player
# game whose contributions are summed after allocation. 
########################################################################################

source("2_short_list_shapley.R", local = TRUE)

# Use the same HCD parent assignments shown in Table 10.
classification <- read.csv(file.path("metadata", "intermediate_causes.csv"))
intermediate_codes <- classification$icause
parent_group <- factor(classification$group, levels = causes)
stopifnot(identical(intermediate_codes, sprintf("I%03d", 1:56)), !anyNA(parent_group))
intermediate_groups <- split(intermediate_codes, parent_group)

intermediate_mc <- function(improvements, log_baseline, draws) {
  # The project uses the same random orderings in every country and sex.
  # Separate calls reproduce its 8,000- and 20,000-permutation runs.
  set.seed(20260905L, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  change <- do.call(rbind, improvements)
  players <- nrow(change)
  stopifnot(identical(rownames(change), intermediate_codes))
  totals <- squares <- numeric(players)
  batch_size <- 80L

  for (start in seq.int(1L, draws, by = batch_size)) {
    n <- min(batch_size, draws - start + 1L)
    orders <- replicate(n, sample.int(players))
    # For each permutation, evaluate e0 before and after every added cause.
    # Store the same prefix length for all draws in adjacent rows.
    log_rate <- matrix(log_baseline, nrow = n, ncol = N_AGE, byrow = TRUE)
    path <- matrix(0, nrow = n * (players + 1L), ncol = N_AGE)
    rows <- seq_len(n)
    path[rows, ] <- log_rate
    for (step in seq_len(players)) {
      log_rate <- log_rate - change[orders[step, ], , drop = FALSE]
      rows <- rows + n
      path[rows, ] <- log_rate
    }
    values <- matrix(life_expectancy_vec(exp(path)), nrow = n)
    marginal <- values[, -1L, drop = FALSE] - values[, -(players + 1L), drop = FALSE]
    by_cause <- matrix(0, nrow = players, ncol = n)
    by_cause[cbind(as.vector(orders), rep(seq_len(n), each = players))] <- as.vector(t(marginal))
    totals <- totals + rowSums(by_cause)
    squares <- squares + rowSums(by_cause^2)
  }
  phi <- totals / draws
  se <- sqrt(pmax(squares / draws - phi^2, 0) / draws)
  names(phi) <- names(se) <- intermediate_codes
  delta <- diff(life_expectancy_vec(exp(rbind(log_baseline,
                                                log_baseline - colSums(change)))))
  stopifnot(abs(sum(phi) - delta) < 1e-9)
  list(phi = phi, se = se, delta = unname(delta))
}

intermediate_stratum <- function(country, sex, data, years, draws) {
  rates <- data$rates[[sex]]
  prepare <- function(cause_rates) {
    cum_improvements(rates$m_all, cause_rates, data$years, years[1], years[2])
  }
  grouped <- prepare(rates$m_group)
  exact <- exact_shapley(grouped$ci, grouped$log_m_base)
  detail <- prepare(rates$m_cause)
  mc <- intermediate_mc(detail$ci, detail$log_m_base, draws)

  # The project archived a root-sum-of-squares diagnostic, which omits
  # covariance between draws for different causes. The paper's appendix
  # compares point estimates and does not use it to construct intervals.
  diagnostic_se <- sqrt(tapply(mc$se^2, parent_group, sum))
  grouped_phi <- tapply(mc$phi, parent_group, sum)
  data.frame(country = country, sex = sex, cause = causes,
             agg16_delta_e0 = round(exact$delta_e0, 4),
             agg16_yrs = round(as.numeric(exact$phi), 4),
             interm56_yrs = round(as.numeric(grouped_phi), 4),
             interm56_se = round(as.numeric(diagnostic_se), 5),
             interm56_delta_e0 = round(mc$delta, 4),
             stringsAsFactors = FALSE)
}

run_intermediate_list <- function() {
  # Match the project precision: round contributions to four decimals before
  # forming the deviations used in Tables 11 through 13.
  short_files <- c(fullwindow = "shapley_short_idr_allcountries_fullwindow.csv",
                   "2001_2013" = "shapley_short_idr_allcountries_2001_2013.csv",
                   USA_1979_2019 = "shapley_results_idr_all_sex_1979_2019.csv")
  paths <- file.path(OUT_DIR, short_files)
  if (!all(file.exists(paths))) stop("Run 2_short_list_shapley.R before stage 5.")
  results <- setNames(vector("list", length(short_files)), names(short_files))
  for (country in COUNTRIES) {
    message("Intermediate list: ", country)
    data <- load_country(country, "interm", groups = intermediate_groups)
    windows <- list(fullwindow = range(data$years), "2001_2013" = c(2001L, 2013L))
    if (country == "USA") windows$USA_1979_2019 <- c(1979L, 2019L)
    for (tag in names(windows)) {
      draws <- if (tag == "USA_1979_2019") 20000L else 8000L
      strata <- lapply(1:3, function(sex) {
        intermediate_stratum(country, sex, data, windows[[tag]], draws)
      })
      results[[tag]][[country]] <- do.call(rbind, strata)
    }
  }
  for (tag in names(results)) {
    short <- read.csv(file.path(OUT_DIR, short_files[[tag]]))
    short <- short[c("country", "sex", "cause", "sex_label", "delta_e0",
                     "shapley_yrs", "shapley_pct")]
    names(short)[5:7] <- c("short_delta_e0", "short_yrs", "short_pct")
    finer <- do.call(rbind, results[[tag]])
    keys <- c("country", "sex", "cause")
    cmp <- merge(short, finer, by = keys)
    stopifnot(!anyDuplicated(cmp[keys]), nrow(cmp) == nrow(short), nrow(cmp) == nrow(finer))
    cmp$diff_A <- round(cmp$agg16_yrs - cmp$short_yrs, 5)
    cmp$diff_B <- round(cmp$interm56_yrs - cmp$short_yrs, 5)
    if (tag == "USA_1979_2019") {
      result <- with(cmp, data.frame(sex, cause, pub_delta = short_delta_e0,
                          pub_yrs = short_yrs, pub_pct = short_pct, A_delta = agg16_delta_e0,
                          A_yrs = agg16_yrs, B_delta = interm56_delta_e0, B_yrs = interm56_yrs,
                          B_se = interm56_se, dA = diff_A, dB = diff_B,
                          B_pct = round(100 * interm56_yrs / interm56_delta_e0, 2)))
      filename <- "USA_1979_2019_interm_vs_short.csv"
    } else {
      result <- cmp
      filename <- paste0("comparison_interm_vs_short_", tag, ".csv")
    }
    write.csv(result, file.path(OUT_DIR, filename), row.names = FALSE)
  }
  invisible(NULL)
}

if (sys.nframe() == 0L) run_intermediate_list()
