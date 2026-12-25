########################################################################################
# Exact Shapley decomposition for the 16 causes on the HCD short list.
# Run from the repository root. Source this file to reuse its functions.
########################################################################################

DATA_ROOT <- Sys.getenv("HCD_DATA_DIR", unset = file.path("data", "all_data"))
OUT_DIR <- Sys.getenv("SHAPLEY_OUTPUT_DIR", unset = "output")

CNAME <- c(CAN = "Canada", CZE = "Czech Republic", DEUTNP = "Germany",
           ESP = "Spain", EST = "Estonia", FRATNP = "France",
           GBRTENW = "England & Wales", JPN = "Japan", LTU = "Lithuania",
           LVA = "Latvia", MDA = "Moldova", NOR = "Norway", POL = "Poland",
           ROU = "Romania", RUS = "Russia", SWE = "Sweden", UKR = "Ukraine",
           USA = "USA")
COUNTRIES <- names(CNAME)  # This ordering also determines the Monte Carlo seeds.
SEX_LABELS <- c("1" = "Male", "2" = "Female", "3" = "Total")
AGE_D <- c("d0", "d1", paste0("d", seq(5, 80, by = 5)), "d85p")
AGE_M <- sub("^d", "m", AGE_D)
N_WIDTH <- c(1, 4, rep(5, 16))  # Closed age intervals; 85+ is open.
N_AGE <- length(AGE_D)
causes <- sprintf("S%03d", 1:16)
CAUSE_LABELS <- setNames(c("Infectious diseases", "Neoplasms", "Blood diseases",
  "Endocrine & metabolic", "Mental & behavioural", "Nervous system",
  "Heart disease", "Cerebrovascular", "Other circulatory", "Acute respiratory",
  "Other respiratory", "Digestive", "Skin & musculoskeletal",
  "Genitourinary & maternal", "Perinatal & congenital", "External causes"), causes)

# Year-by-age counts/rates, ordered identically across causes and sexes.
make_mat <- function(df, sex_val, cause_code, col_names) {
  rows <- df[df$sex == sex_val & df$cause == cause_code, , drop = FALSE]
  rows <- rows[order(rows$year), , drop = FALSE]
  if (!nrow(rows) || anyDuplicated(rows$year)) {
    stop("Missing series or duplicate years for sex ", sex_val, ", cause ", cause_code)
  }
  mat <- as.matrix(rows[, col_names, drop = FALSE])
  rownames(mat) <- rows$year
  mat
}

load_country <- function(country, list_name = c("short", "interm"), groups = NULL) {
  list_name <- match.arg(list_name)
  cause_codes <- if (list_name == "short") causes else sprintf("I%03d", 1:56)
  all_code <- if (list_name == "short") "S000" else "I000"
  stem <- file.path(DATA_ROOT, country, "Reconstructed", country)
  d <- read.csv(paste0(stem, "_d_", list_name, "_idr.csv"))
  m <- read.csv(paste0(stem, "_m_", list_name, "_idr.csv"))
  all_years <- sort(unique(d$year))
  extract <- function(df, sex, cause, cols) {
    mat <- make_mat(df, sex, cause, cols)
    if (!identical(as.integer(rownames(mat)), all_years)) {
      stop(country, " has inconsistent years for sex ", sex, ", cause ", cause)
    }
    mat
  }
  sex_data <- lapply(1:2, function(sex) {
    deaths <- extract(d, sex, all_code, AGE_D)
    rate <- extract(m, sex, all_code, AGE_M) / 1e6
    exposure <- deaths / rate
    exposure[!is.finite(exposure)] <- 0
    by_cause <- setNames(lapply(cause_codes, function(cause) {
      counts <- extract(d, sex, cause, AGE_D)
      if (list_name == "interm") counts[is.na(counts)] <- 0
      counts
    }), cause_codes)
    by_group <- lapply(groups, function(codes) Reduce("+", by_cause[codes]))
    list(deaths = deaths, exposure = exposure, rate = rate, by_cause = by_cause,
         by_group = by_group)
  })
  male <- sex_data[[1]]
  female <- sex_data[[2]]
  # Combine counts and exposures before deriving rates for both sexes together.
  exposure <- male$exposure + female$exposure
  total_rate <- (male$deaths + female$deaths) / exposure
  total_rate[!is.finite(total_rate)] <- 0
  combined <- list(exposure = exposure, rate = total_rate,
                   by_cause = Map("+", male$by_cause, female$by_cause),
                   by_group = Map("+", male$by_group, female$by_group))
  rates <- lapply(c(sex_data, list(combined)), function(sx) {
    list(m_all = sx$rate, m_cause = lapply(sx$by_cause, function(d) d / sx$exposure),
         m_group = lapply(sx$by_group, function(d) d / sx$exposure))
  })
  list(years = all_years, rates = rates)
}

# Abridged life expectancy at birth, one mortality schedule per matrix row.
life_expectancy_vec <- function(mx_mat) {
  survivorship <- rep(1, nrow(mx_mat))
  person_years <- matrix(0, nrow(mx_mat), N_AGE)
  for (i in seq_along(N_WIDTH)) {
    width <- N_WIDTH[i]
    rate <- mx_mat[, i]
    ax <- if (i == 1L) ifelse(rate >= 0.107, 0.330, 0.045 + 2.684 * rate) else width / 2
    qx <- pmin(width * rate / (1 + (width - ax) * rate), 1)
    survivors <- survivorship * (1 - qx)
    person_years[, i] <- width * survivors + ax * (survivorship * qx)
    survivorship <- survivors
  }
  total <- survivorship / mx_mat[, N_AGE]
  for (i in rev(seq_along(N_WIDTH))) total <- total + person_years[, i]
  total
}

# Allocate annual log-mortality improvements using the preceding year's cause shares.
cum_improvements <- function(m_all, m_cause, years, T0, T1) {
  stopifnot(T0 < T1, all(seq(T0, T1) %in% years))
  idx <- which(years >= T0 & years <= T1)
  from <- head(idx, -1)
  to <- tail(idx, -1)
  changes <- -log(m_all[to, , drop = FALSE] / m_all[from, , drop = FALSE])
  invalid <- !is.finite(changes)
  changes[invalid] <- 0  # Same zero-rate convention as the archived analyses.
  ci <- lapply(m_cause, function(rate) {
    share <- rate[from, , drop = FALSE] / m_all[from, , drop = FALSE]
    share[!is.finite(share)] <- 0
    improvement <- numeric(N_AGE)
    for (i in seq_along(from)) improvement <- improvement + share[i, ] * changes[i, ]
    improvement
  })
  log_base <- log(m_all[idx[1], ])
  end_to_end <- -log(m_all[tail(idx, 1), ] / m_all[idx[1], ])
  finite <- is.finite(end_to_end)
  list(ci = ci, log_m_base = log_base, n_years = length(idx), n_zeroed = sum(invalid),
       resid_max = max(abs(m_all - Reduce("+", m_cause)), na.rm = TRUE),
       add_err = max(abs(end_to_end[finite] - Reduce("+", ci)[finite])))
}

# The same 65,536 coalition memberships and factorial weights apply to every run.
coalition_grid <- local({
  players <- length(causes)
  masks <- seq_len(2^players) - 1L
  bits <- bitwShiftL(1L, seq_len(players) - 1L)
  included <- vapply(bits, function(bit) bitwAnd(masks, bit) != 0L, logical(length(masks)))
  storage.mode(included) <- "integer"
  weights <- factorial(0:(players - 1)) * factorial((players - 1):0) / factorial(players)
  list(included = included, bits = bits, weights = weights[rowSums(included) + 1L])
})

exact_shapley <- function(ci, log_m_base) {
  grid <- coalition_grid
  stopifnot(length(ci) == ncol(grid$included))
  improvement <- grid$included %*% do.call(rbind, ci)
  rates <- exp(matrix(log_m_base, nrow(improvement), N_AGE, byrow = TRUE) - improvement)
  v <- life_expectancy_vec(rates)
  phi <- vapply(seq_along(ci), function(i) {
    without <- which(grid$included[, i] == 0L)
    with <- without + grid$bits[i]
    sum(grid$weights[without] * (v[with] - v[without]))
  }, numeric(1))
  names(phi) <- names(ci)
  baseline <- v[1]
  target <- v[length(v)]
  delta <- target - baseline
  solo <- v[grid$bits + 1L] - baseline
  list(phi = phi, e0_base = baseline, e0_target = target, delta_e0 = delta,
       prop_phi = solo / sum(solo) * delta, shap_err = abs(sum(phi) - delta))
}

# Apply one estimator across each country's full sequence, the common window,
# and the separate US case study. Return errors if any required country or year is missing.
run_short_windows <- function(estimator, filenames) {
  windows <- list(fullwindow = NULL, "2001_2013" = c(2001L, 2013L),
                  USA_1979_2019 = c(1979L, 2019L))
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  for (tag in names(windows)) {
    countries <- if (tag == "USA_1979_2019") "USA" else COUNTRIES
    results <- lapply(countries, function(country) {
      data <- load_country(country)
      window <- windows[[tag]]
      if (is.null(window)) window <- range(data$years)
      stopifnot(all(seq(window[1], window[2]) %in% data$years))
      message(country, " ", window[1], "-", window[2])
      do.call(rbind, lapply(1:3, function(sex) {
        estimator(data$rates[[sex]], data$years, country, sex, window[1], window[2], tag)
      }))
    })
    table <- do.call(rbind, results)
    path <- file.path(OUT_DIR, filenames[[tag]])
    write.csv(table, path, row.names = FALSE)
    message("Wrote ", path, " (", nrow(table), " rows)")
  }
  invisible(NULL)
}

short_shapley_result <- function(rates, years, country, sex, t0, t1, tag) {
  ci <- cum_improvements(rates$m_all, rates$m_cause, years, t0, t1)
  ex <- exact_shapley(ci$ci, ci$log_m_base)
  data.frame(country, country_name = unname(CNAME[country]), t0, t1, n_years = ci$n_years,
             sex, sex_label = unname(SEX_LABELS[sex]), cause = causes,
             cause_label = unname(CAUSE_LABELS), e0_base = round(ex$e0_base, 4),
             e0_target = round(ex$e0_target, 4), delta_e0 = round(ex$delta_e0, 4),
             shapley_yrs = round(ex$phi, 4), shapley_pct = round(100 * ex$phi / ex$delta_e0, 2),
             prop_yrs = round(ex$prop_phi, 4), prop_pct = round(100 * ex$prop_phi / ex$delta_e0, 2),
             diff_yrs = round(ex$phi - ex$prop_phi, 4), chk_constraintA = signif(ci$resid_max, 3),
             chk_improv_add = signif(ci$add_err, 3), chk_shapley_add = signif(ex$shap_err, 3),
             n_zero_cells = ci$n_zeroed, row.names = NULL)
}

run_short_shapley <- function() {
  run_short_windows(short_shapley_result, c(
    fullwindow = "shapley_short_idr_allcountries_fullwindow.csv",
    "2001_2013" = "shapley_short_idr_allcountries_2001_2013.csv",
    USA_1979_2019 = "shapley_results_idr_all_sex_1979_2019.csv"))
}

if (sys.nframe() == 0L) run_short_shapley()
