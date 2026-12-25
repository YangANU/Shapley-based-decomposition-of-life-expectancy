########################################################################################
# Endpoint symmetrised Arriaga decomposition for the HCD short list.
########################################################################################

source("2_short_list_shapley.R", local = TRUE)

# Survivors, person-years lived and total future person-years in each age band.
abridged_table <- function(mx) {
  closed <- seq_along(N_WIDTH)
  ax <- N_WIDTH / 2
  ax[1] <- if (mx[1] >= 0.107) 0.330 else 0.045 + 2.684 * mx[1]
  qx <- pmin(N_WIDTH * mx[closed] / (1 + (N_WIDTH - ax) * mx[closed]), 1)
  lx <- cumprod(c(1, 1 - qx))
  Lx <- c(N_WIDTH * lx[-1] + ax * (lx[closed] * qx), lx[N_AGE] / mx[N_AGE])
  list(lx = lx, Lx = Lx, Tx = rev(cumsum(rev(Lx))))
}

# Direct and indirect effects for one direction of the comparison.
arriaga_by_age <- function(a, b) {
  x <- seq_along(N_WIDTH)
  direct <- a$lx[x] * (b$Lx[x] / b$lx[x] - a$Lx[x] / a$lx[x])
  indirect <- b$Tx[x + 1] * (a$lx[x] / b$lx[x] - a$lx[x + 1] / b$lx[x + 1])
  last <- N_AGE
  terminal <- a$lx[last] * (b$Tx[last] / b$lx[last] - a$Tx[last] / a$lx[last])
  c(direct + indirect, terminal)
}

endpoint_arriaga_result <- function(rates, years, country, sex, t0, t1, tag) {
  start <- match(t0, years)
  end <- match(t1, years)
  a <- abridged_table(rates$m_all[start, ])
  b <- abridged_table(rates$m_all[end, ])
  delta <- b$Tx[1] - a$Tx[1]
  age_effect <- (arriaga_by_age(a, b) - arriaga_by_age(b, a)) / 2
  change <- rates$m_all[end, ] - rates$m_all[start, ]
  # The source sets sensitivity to zero for negligible all-cause changes.
  usable <- abs(change) > 1e-10
  sensitivity <- numeric(N_AGE)
  sensitivity[usable] <- age_effect[usable] / change[usable]
  phi <- vapply(rates$m_cause, function(rate) {
    rate[!is.finite(rate)] <- 0
    sum(sensitivity * (rate[end, ] - rate[start, ]))
  }, numeric(1))
  data.frame(country, country_name = unname(CNAME[country]), t0, t1, n_years = end - start + 1L,
             sex, sex_label = unname(SEX_LABELS[sex]), cause = causes, method = "endpoint",
             delta_e0 = round(delta, 4), arriaga_yrs = round(phi, 4),
             arriaga_pct = round(100 * phi / delta, 2),
             chk_additivity = signif(abs(sum(phi) - delta), 3),
             n_guarded = sum(!usable), n_cells = N_AGE, max_abs_s = round(max(abs(sensitivity)), 2),
             row.names = NULL)
}

run_endpoint_arriaga <- function() {
  tags <- c("fullwindow", "2001_2013", "USA_1979_2019")
  filenames <- sprintf("arriaga_short_idr_allcountries_%s.csv", tags)
  run_short_windows(endpoint_arriaga_result, setNames(filenames, tags))
}

if (sys.nframe() == 0L) run_endpoint_arriaga()
