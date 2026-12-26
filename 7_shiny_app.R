########################################################################################
# Shapley decomposition explorer.
########################################################################################

# Change the repository root when launched with an absolute script path.
if (sys.nframe() == 0L) {
  arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(arg)) setwd(dirname(normalizePath(sub("^--file=", "", arg[1]))))
}
library(shiny)
library(DT)
source("3_endpoint_arriaga.R", local = TRUE)
source("5_intermediate_list.R", local = TRUE)

country_labels <- CNAME
country_labels["USA"] <- "United States"
age_labels <- c("All ages", "Under 1", "1-4", paste0(seq(5, 80, 5), "-", seq(9, 84, 5)), "85+")
age_keys <- c("all", AGE_D)
study_tag <- "USA_1979_2019"
common_tag <- "2001_2013"

# Age-specific extension of the manuscript's game. For each coalition S,
# decompose e0(S) - e0(empty) into midpoint age effects. The differences
# between successive ages telescope, including the open 85+ interval.
coalition_values <- function(mx, baseline) {
  n <- nrow(mx)
  survival <- matrix(1, n, N_AGE)
  person_time <- matrix(0, n, N_AGE)
  for (i in seq_along(N_WIDTH)) {
    rate <- mx[, i]
    width <- N_WIDTH[i]
    ax <- if (i == 1L) ifelse(rate >= 0.107, 0.330, 0.045 + 2.684 * rate) else width / 2
    q <- pmin(width * rate / (1 + (width - ax) * rate), 1)
    survival[, i + 1L] <- survival[, i] * (1 - q)
    person_time[, i] <- width * survival[, i + 1L] + ax * (survival[, i] * q)
  }
  person_time[, N_AGE] <- survival[, N_AGE] / mx[, N_AGE]
  values <- matrix(0, n, length(age_keys), dimnames = list(NULL, age_keys))
  remaining <- next_midpoint <- numeric(n)
  for (i in N_AGE:1L) {
    remaining <- remaining + person_time[, i]
    midpoint <- (survival[, i] + baseline$lx[i]) / 2 *
      (remaining / survival[, i] - baseline$Tx[i] / baseline$lx[i])
    values[, i + 1L] <- midpoint - next_midpoint
    next_midpoint <- midpoint
  }
  values[, 1L] <- remaining - baseline$Tx[1L]
  values
}

# Evaluate each short-list coalition once. The same values supply both the
# exact factorial-weight calculation and the sampled permutation paths.
short_coalitions <- function(change, log_base, baseline) {
  improvement <- coalition_grid$included %*% change
  schedules <- exp(matrix(log_base, nrow(improvement), N_AGE, byrow = TRUE) - improvement)
  values <- coalition_values(schedules, baseline)
  exact <- matrix(0, length(causes), length(age_keys), dimnames = list(causes, age_keys))
  for (j in seq_along(causes)) {
    before <- which(coalition_grid$included[, j] == 0L)
    after <- before + coalition_grid$bits[j]
    exact[j, ] <- crossprod(coalition_grid$weights[before], values[after, ] - values[before, ])
  }
  list(exact = exact, values = values)
}

# One column of orders is one permutation. Stack paths by step, then subtract
# consecutive steps and restore cause order within each draw.
permutation_batch <- function(orders, change, log_base, baseline, grid_values) {
  players <- nrow(orders)
  n <- ncol(orders)
  if (!is.null(grid_values)) {
    indices <- matrix(1L, n, players + 1L)
    for (j in seq_len(players)) {
      indices[, j + 1L] <- indices[, j] + coalition_grid$bits[orders[j, ]]
    }
    path <- grid_values[as.vector(indices), ]
  } else {
    current <- matrix(log_base, n, N_AGE, byrow = TRUE)
    rates <- matrix(0, n * (players + 1L), N_AGE)
    rows <- seq_len(n)
    rates[rows, ] <- current
    for (j in seq_len(players)) {
      current <- current - change[orders[j, ], , drop = FALSE]
      rows <- rows + n
      rates[rows, ] <- current
    }
    path <- coalition_values(exp(rates), baseline)
  }
  before <- seq_len(n * players)
  draw <- rep(seq_len(n), times = players)
  index <- (draw - 1L) * players + as.vector(t(orders))
  marginal <- matrix(0, length(before), length(age_keys))
  marginal[index, ] <- path[before + n, ] - path[before, ]
  marginal
}

# Preserve the seeds in stages 4 and 5. Aggregate each permutation before
# estimating group SEs so covariance between causes is retained.
permutation_results <- function(change, log_base, baseline, grid_values, country, sex, tag) {
  detailed <- is.null(grid_values)
  if (detailed) {
    checkpoints <- if (tag == study_tag) 20000L else 8000L
    seed <- 20260905L
  } else {
    checkpoints <- c(100L, 1000L, 10000L)
    offset <- if (tag == study_tag) 99000L + sex else {
      1000L * match(country, COUNTRIES) + 10L * sex + match(tag, c("fullwindow", common_tag))
    }
    seed <- 20261024L + offset
  }
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  codes <- if (detailed) c(intermediate_codes, causes) else causes
  totals <- squares <- matrix(0, length(codes), length(age_keys), dimnames = list(codes, age_keys))
  result <- list()
  done <- 0L
  players <- nrow(change)
  for (target in checkpoints) {
    while (done < target) {
      n <- min(200L, target - done)
      orders <- replicate(n, sample.int(players))
      marginal <- permutation_batch(orders, change, log_base, baseline, grid_values)
      if (detailed) {
        group_id <- rep(as.integer(parent_group), n) +
          rep((seq_len(n) - 1L) * length(causes), each = players)
        groups <- rowsum(marginal, group_id, reorder = FALSE)
        marginal <- rbind(marginal, groups)
        ids <- c(rep(seq_len(players), n), players + rep(seq_along(causes), n))
      } else {
        ids <- rep(seq_len(players), n)
      }
      totals <- totals + rowsum(marginal, ids, reorder = FALSE)
      squares <- squares + rowsum(marginal^2, ids, reorder = FALSE)
      done <- done + n
    }
    estimate <- totals / done
    variance <- pmax(squares / done - estimate^2, 0)
    se <- sqrt(variance / (done - 1L))
    result[[as.character(done)]] <- list(estimate = estimate, se = se)
  }
  result
}

# Decompose one country, window and sex at all 19 ages and at birth.
compute_results <- function(data, country, sex, tag, detailed) {
  years <- switch(tag, fullwindow = range(data$years), "2001_2013" = c(2001L, 2013L),
                  USA_1979_2019 = c(1979L, 2019L))
  stopifnot(tag != study_tag || country == "USA")
  rates <- data$rates[[sex]]
  imp <- cum_improvements(rates$m_all, rates$m_cause, data$years, years[1], years[2])
  change <- do.call(rbind, imp$ci)
  start <- match(years[1], data$years)
  end <- match(years[2], data$years)
  base <- abridged_table(exp(imp$log_m_base))
  grid <- if (!detailed) short_coalitions(change, imp$log_m_base, base)
  draws <- permutation_results(change, imp$log_m_base, base, grid$values, country, sex, tag)
  target <- exp(imp$log_m_base - colSums(change))
  delta <- coalition_values(matrix(target, nrow = 1L), base)[1L, ]
  if (!detailed) {
    stopifnot(max(abs(colSums(grid$exact) - delta)) < 1e-8)
  }
  for (draw in draws) {
    estimate <- draw$estimate
    stopifnot(max(abs(estimate[, 1] - rowSums(estimate[, -1]))) < 1e-8,
              max(abs(colSums(estimate[causes, ]) - delta)) < 1e-8)
  }
  # The benchmark applies symmetrised endpoint sensitivity to changes in
  # cause-specific rates, following stage 3.
  a <- abridged_table(rates$m_all[start, ])
  b <- abridged_table(rates$m_all[end, ])
  age_effect <- (arriaga_by_age(a, b) - arriaga_by_age(b, a)) / 2
  diff_rate <- rates$m_all[end, ] - rates$m_all[start, ]
  sensitivity <- ifelse(abs(diff_rate) > 1e-10, age_effect / diff_rate, 0)
  arriaga <- t(vapply(rates$m_cause, function(rate) {
    rate[!is.finite(rate)] <- 0
    effect <- (rate[end, ] - rate[start, ]) * sensitivity
    c(sum(effect), effect)
  }, numeric(length(age_keys))))
  colnames(arriaga) <- age_keys
  if (detailed) arriaga <- rbind(arriaga, rowsum(arriaga, parent_group, reorder = FALSE))
  list(years = years, start_e0 = as.numeric(base$Tx[1]), delta = delta,
       exact = grid$exact, draws = draws, arriaga = arriaga)
}

# A small local results cache lets the app run from a completed analysis.
# Store derived estimates only. Changing an input invalidates its cache.
cache_dir <- file.path(OUT_DIR, "shiny")
cache_key <- function(country, sex, tag, list_name) {
  file.path(cache_dir, sprintf("%s_%s_%s_%s.rds", country, sex, tag, list_name))
}
cache_version <- "midpoint-1"
analysis_result <- function(country, sex, tag, list_name) {
  stopifnot(country %in% COUNTRIES, sex %in% 1:3, list_name %in% c("short", "interm"),
            tag %in% c("fullwindow", common_tag, study_tag), tag != study_tag || country == "USA")
  path <- cache_key(country, sex, tag, list_name)
  inputs <- file.path(DATA_ROOT, country, "Reconstructed",
                      sprintf("%s_%s_%s_idr.csv", country, c("d", "m"), list_name))
  available <- all(file.exists(inputs))
  if (available) hashes <- unname(tools::md5sum(inputs))
  if (file.exists(path)) {
    cached <- tryCatch(readRDS(path), error = function(e) NULL)
    if (identical(cached$version, cache_version) &&
        (!available || identical(hashes, cached$hashes))) return(cached$result)
  }
  if (!available) {
    stop("Set HCD_DATA_DIR to the all_data folder and restart the app. Missing ",
         basename(inputs[!file.exists(inputs)][1]), ".", call. = FALSE)
  }
  data <- load_country(country, list_name)
  result <- compute_results(data, country, sex, tag, list_name == "interm")
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  if (file.access(cache_dir, 2) == 0L) {
    tmp <- tempfile(tmpdir = cache_dir)
    on.exit(unlink(tmp))
    saveRDS(list(version = cache_version, hashes = hashes, result = result), tmp)
    file.rename(tmp, path)
  }
  result
}

# Each age is a column of the same exact and permutation calculations.
# The grouped intermediate estimates are compared with the short-list game.
selection_rows <- function(short, finer, view, age, permutations) {
  individual <- view == "individual"
  grouped <- view == "grouped"
  codes <- if (individual) intermediate_codes else causes
  result <- if (view == "short") short else finer
  draws <- if (view == "short") permutations else names(result$draws)[1]
  sample <- result$draws[[draws]]
  estimate <- sample$estimate[codes, age]
  se <- sample$se[codes, age]
  exact <- if (individual) rep(NA_real_, length(codes)) else short$exact[codes, age]
  labels <- if (individual) classification$cause_name else unname(CAUSE_LABELS[codes])
  rows <- data.frame(code = codes, cause = labels, exact = exact, estimate = estimate,
                     se = se, lower = estimate - 1.96 * se, upper = estimate + 1.96 * se,
                     arriaga = result$arriaga[codes, age],
                     share = 100 * (if (individual) estimate else exact) / short$delta["all"],
                     stringsAsFactors = FALSE, row.names = NULL)
  if (individual) {
    rows$parent <- as.character(parent_group)
    rows$parent_exact <- unname(short$exact[rows$parent, age])
  }
  if (grouped) rows$deviation <- estimate - exact
  years <- result$years
  stopifnot(identical(short$years, years))
  rows <- rows[order(if (individual) -estimate else -exact, codes), ]
  list(rows = rows, draws = as.integer(draws), years = years, start = result$start_e0,
       total = unname(result$delta["all"]), selected = unname(result$delta[age]), view = view)
}

# The manuscript tables preserve the published populations and windows.
paper_titles <- c(
  "1. Short-list causes and ICD-10 codes", "2. Population coverage",
  "3. Life expectancy and the Arriaga comparison", "4. Three leading causes",
  "5. Distribution across 18 countries", "6. Monte Carlo results, full windows",
  "7. Monte Carlo results, common window", "8. US contributions by sex",
  "9. US Monte Carlo estimates", "10. Intermediate causes and parent groups",
  "11. Agreement between classifications", "12. Largest deviations by population",
  "13. US estimates by classification"
)
paper_files <- c("table_01_short_causes", "table_02_coverage", "table_03_life_expectancy",
                 "table_04_leading_causes", "table_05_distribution", "table_06_mc_full",
                 "table_07_mc_common", "table_08_us_shapley", "table_09_us_mc",
                 "table_10_intermediate_causes", "table_11_partition_agreement",
                 "table_12_deviation_by_country", "table_13_us_partition",
                 "arriaga_comparison_summary", "arriaga_rank_agreement", "mc_coverage")
paper_titles <- c(paper_titles, "Arriaga sign and rank summary",
                  "Leading causes by method", "Permutation coverage")
papers_by_tab <- list(short = c(1:7, 14:16), intermediate = 10:12, usa = c(8, 9, 13))

paper_widget <- function(id) {
  file <- file.path(OUT_DIR, "tables", paste0(paper_files[id], ".csv"))
  validate(need(file.exists(file), "Run 0_reproduce.R to generate the manuscript tables."))
  x <- read.csv(file, check.names = FALSE, na.strings = c("", "NA"))
  if ("window" %in% names(x)) {
    x$window <- ifelse(x$window == "fullwindow", "Full", "2001-2013")
  }
  names(x) <- gsub("_", " ", names(x), fixed = TRUE)
  names(x) <- sub("^([a-z])", "\\U\\1", names(x), perl = TRUE)
  names(x) <- sub("Icd10", "ICD-10", names(x), fixed = TRUE)
  names(x) <- sub("Delta e0", "Change in e0 (yr)", names(x), fixed = TRUE)
  names(x) <- sub(" pct", " (%)", names(x), fixed = TRUE)
  names(x) <- sub(" yrs", " (yr)", names(x), fixed = TRUE)
  names(x) <- sub("Se thousandths", "SE (0.001 yr)", names(x), fixed = TRUE)
  names(x) <- sub("dev thousandths", "deviation (0.001 yr)", names(x), fixed = TRUE)
  names(x) <- sub("Mc est", "MC estimate", names(x), fixed = TRUE)
  names(x) <- sub("Ci lo", "95% CI lower", names(x), fixed = TRUE)
  names(x) <- sub("Ci hi", "95% CI upper", names(x), fixed = TRUE)
  datatable(x, rownames = FALSE, selection = "none", class = "compact hover",
            options = list(dom = "ftip", pageLength = 18, scrollX = TRUE, order = list(),
                           language = list(search = "Find", emptyTable = "No results")))
}

# Signed bars share a zero and a scale within the current selection.
contribution_bars <- function(values) {
  limits <- range(0, values)
  span <- diff(limits)
  if (span == 0) span <- 1
  zero <- -100 * limits[1] / span
  width <- 100 * abs(values) / span
  left <- pmin(zero, zero + 100 * values / span)
  sprintf(paste0('<div aria-hidden="true" class="bar-track">',
                 '<i class="%s" style="left:%.4f%%;width:%.4f%%"></i>',
                 '<b style="left:%.4f%%"></b></div>'),
          ifelse(values < 0, "loss", "gain"), left, width, zero)
}

# Use extra precision for small estimates, especially at individual ages.
format_years <- function(x, digits = 5L) {
  small <- x != 0 & abs(x) < 10^(-digits)
  result <- sprintf("%.*f", as.integer(digits), x)
  result[small] <- sprintf("%.2e", x[small])
  result
}

contribution_widget <- function(selection) {
  x <- selection$rows
  individual <- selection$view == "individual"
  grouped <- selection$view == "grouped"
  labels <- paste0('<span class="code">', x$code, '</span> ', htmltools::htmlEscape(x$cause))
  values <- if (individual) x$estimate else x$exact
  # Keep at least one digit beyond the leading digit of each nonzero SE.
  precision <- ifelse(x$se > 0, pmin(10, pmax(5, 1 - floor(log10(x$se)))), 5)
  shown <- data.frame(Cause = labels, Years = contribution_bars(values), check.names = FALSE)
  if (individual) {
    shown$Group <- x$parent
    shown[["Exact (parent)"]] <- format_years(x$parent_exact, precision)
  } else {
    shown[[if (grouped) "Exact (16)" else "Exact"]] <- format_years(x$exact, precision)
  }
  shown[[if (grouped) "Estimate (56)" else "Estimate"]] <- format_years(x$estimate, precision)
  shown[["MC SE"]] <- format_years(x$se, pmax(6L, precision + 1L))
  shown[["95% CI"]] <- sprintf("[%s, %s]", format_years(x$lower, precision), format_years(x$upper, precision))
  if (grouped) {
    shown[["Difference"]] <- format_years(x$deviation, precision)
  } else if (!individual) {
    shown[["Share (%)"]] <- sprintf("%.2f", x$share)
    shown[["Arriaga"]] <- format_years(x$arriaga)
  }
  options <- list(
    dom = if (individual) "ftip" else "t", paging = individual, pageLength = 14,
    autoWidth = FALSE, order = list(), language = list(search = "Find a cause"),
    columnDefs = list(
      list(orderable = FALSE, targets = c(1L, match("95% CI", names(shown)) - 1L)),
      list(className = "cause-name", targets = 0L),
      list(className = "bar-column", targets = 1L),
      list(className = "number", targets = 2:(ncol(shown) - 1L))
    )
  )
  datatable(shown, rownames = FALSE, escape = -(1:2), selection = "none",
            class = "compact hover", options = options)
}

analysis_ui <- function(id) {
  ns <- NS(id)
  us <- id == "usa"
  countries <- if (us) country_labels["USA"] else sort(country_labels)
  windows <- c("Full window" = "fullwindow", "Common (2001-2013)" = common_tag)
  if (us) windows <- c("US study (1979-2019)" = study_tag, windows)
  views <- c("Short list" = "short", "16 parent groups" = "grouped", "56 causes" = "individual")
  if (id == "intermediate") views <- views[-1]
  numbers <- papers_by_tab[[id]]
  picker <- function(key, label, choices, selected = NULL) {
    selectInput(ns(key), label, choices, selected, selectize = FALSE, width = "100%")
  }
  tagList(
    div(class = "filters",
        picker("country", "Country", setNames(names(countries), countries), if (us) "USA" else "EST"),
        picker("sex", "Sex", c("Both sexes" = "3", "Male" = "1", "Female" = "2")),
        picker("age", "Age", setNames(age_keys, age_labels)),
        picker("window", "Window", windows),
        if (id != "short") picker("view", "Cause breakdown", views),
        if (id != "intermediate") conditionalPanel(
          if (us) "input.view === 'short'" else "true",
          picker("permutations", "Permutations", c("100" = "100", "1,000" = "1000", "10,000" = "10000"), "1000"),
          ns = ns
        )
    ),
    uiOutput(ns("summary")),
    div(class = "report",
        div(class = "report-heading",
            tags$h2("Contributions to \u0394e\u2080"),
            tags$a(href = paste0("#", ns("paper")), "Manuscript tables \u2193")),
        uiOutput(ns("explanation")),
        div(class = "table-wrap", DTOutput(ns("contributions"))),
        tags$p(class = "footnote",
               "All contributions and standard errors are in years. The 95% intervals measure ",
               "permutation uncertainty. Bars show exact contributions where available and ",
               "estimates for individual intermediate causes.")
    ),
    div(id = ns("paper"), class = "report manuscript",
        div(class = "report-heading", tags$h2("Manuscript tables"),
            tags$a(href = "#explorer", "Back to filters \u2191")),
        tags$p(class = "footnote", "These tables retain the populations, ages and windows used in the paper."),
        picker("paper_id", "Table", setNames(numbers, paper_titles[numbers])),
        DTOutput(ns("paper_table"))
    )
  )
}

analysis_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    view <- reactive(if (id == "short") "short" else req(input$view))
    # Age and draw count filter existing matrices and never resample.
    get_result <- function(list_name) {
      req(input$country, input$sex, input$window)
      validate(need(id != "usa" || input$country == "USA", "Select the United States."))
      tryCatch(analysis_result(input$country, as.integer(input$sex), input$window, list_name),
               error = function(e) validate(need(FALSE, conditionMessage(e))))
    }
    short <- reactive(get_result("short"))
    finer <- reactive(get_result("interm"))
    selected <- reactive({
      req(input$age)
      kind <- view()
      count <- if (kind == "short") req(input$permutations) else NULL
      selection_rows(short(), if (kind != "short") finer(), kind, input$age, count)
    })
    output$summary <- renderUI({
      item <- selected()
      sex <- if (input$sex == "3") "Both sexes" else SEX_LABELS[[input$sex]]
      age <- age_labels[match(input$age, age_keys)]
      years <- paste(item$years, collapse = "\u2013")
      metric <- function(label, value) div(class = "metric", span(label), tags$strong(value))
      div(class = "summary-strip",
          div(class = "place", tags$h2(country_labels[[input$country]]),
              span(paste(years, sex, age, sep = "  \u00b7  "))),
          metric("Life expectancy at birth", sprintf("%.2f \u2192 %.2f", item$start, item$start + item$total)),
          metric("All-age \u0394e\u2080", sprintf("%+.4f yr", item$total)),
          if (input$age != "all") metric("Age contribution", paste(format_years(item$selected), "yr")),
          metric("Permutations", format(item$draws, big.mark = ",", scientific = FALSE)))
    })
    output$explanation <- renderUI({
      note <- switch(view(),
        short = "Exact values use all 65,536 coalitions. Shares use the all-age change in life expectancy.",
        grouped = paste("Exact values use the 16-cause short list. Estimates sum the 56 intermediate causes",
                        "within each parent group on every draw. Difference equals estimate minus exact."),
        individual = paste("Each estimate and interval applies to an individual cause. Exact (parent) is the",
                           "short-list total for its group, repeated for all causes in the group.",
                           "The 56-cause game is estimated by permutation."))
      tags$p(class = "footnote", note,
             if (req(input$age) != "all") " Age-specific values extend the paper using midpoint age effects for each coalition.")
    })
    output$contributions <- renderDT(contribution_widget(selected()), server = FALSE)
    output$paper_table <- renderDT(paper_widget(as.integer(req(input$paper_id))), server = FALSE)
    selected
  })
}

app_css <- "
  :root { --ink:#172e3b; --muted:#536976; --rule:#d6e1e3; --teal:#006e67; }
  body { font-family: 'Segoe UI',Arial,sans-serif; background:#f4f7f7; color:var(--ink);
    border-top:4px solid var(--teal); font-size:15px; }
  .container-fluid { max-width:1390px; padding:0 4% 50px; }
  h1,h2 { margin:0; color:var(--ink); }
  h1 { font:normal clamp(26px,3vw,39px)/1.15 Georgia,serif; margin:28px 0 17px; letter-spacing:-.6px; }
  h2 { font-size:21px; font-weight:600; line-height:1.35; }
  a,a:hover { color:var(--teal); font-weight:600; }
  .nav-tabs { border-bottom:1px solid #bbcdd0; display:flex; gap:28px; }
  .nav-tabs:before,.nav-tabs:after { display:none; }
  .nav-tabs > li > a,.nav-tabs > li > a:hover,.nav-tabs > li.active > a,
  .nav-tabs > li.active > a:focus,.nav-tabs > li.active > a:hover {
    border:0; border-radius:0; padding:11px 0; margin:0; color:var(--muted);
    background:transparent; border-bottom:3px solid transparent; font-size:16px; }
  .nav-tabs > li.active > a,.nav-tabs > li.active > a:focus,.nav-tabs > li.active > a:hover,
  .nav-tabs > li > a:hover { color:var(--teal); border-bottom-color:var(--teal); }
  .filters { display:flex; flex-wrap:wrap; gap:14px; align-items:end; margin:20px 0; }
  .filters > * { flex:1 1 137px; min-width:0; }
  .filters > :first-child,.filters > :nth-child(4) { flex-grow:1.45; flex-basis:170px; }
  .filters .form-group { margin:0; }
  label.control-label { color:#3a5460; font-size:13px; font-weight:600; margin-bottom:6px; }
  select.form-control { height:39px; font-size:14px; border:1px solid #bfd0d3;
    border-radius:5px; padding:5px 10px; color:var(--ink); box-shadow:none; }
  select.form-control:focus { border-color:var(--teal); box-shadow:0 0 0 2px #bce1d8; }
  .summary-strip { display:flex; flex-wrap:wrap; gap:16px; align-items:center;
    background:#153b45; color:white; padding:20px 24px; border-radius:8px; }
  .summary-strip .place { flex:1.5 1 225px; }
  .summary-strip h2 { color:white; font:normal 27px Georgia,serif; margin-bottom:3px; }
  .summary-strip span { color:#c6dede; font-size:13px; }
  .metric { flex:1 1 135px; border-left:1px solid #47636b; padding-left:21px; }
  .metric strong { display:block; font-size:20px; font-weight:600; font-variant-numeric:tabular-nums; }
  .report { background:white; margin:19px 0; padding:22px 25px 16px;
    border:1px solid #dfe7e8; border-radius:8px; }
  .report-heading { display:flex; gap:12px; justify-content:space-between; align-items:center; }
  .report-heading a { font-size:14px; }
  .footnote { font-size:13px; color:var(--muted); margin:7px 0 13px; line-height:1.5; }
  .table-wrap { overflow-x:auto; margin:4px 0 13px; }
  .table-wrap .datatables { min-width:920px; }
  table.dataTable { width:100% !important; font-size:14px; color:var(--ink); font-variant-numeric:tabular-nums; }
  table.dataTable.compact thead th { padding:11px 20px 11px 10px; background-color:#eaf2f2;
    border:0; white-space:nowrap; font-size:13px; color:#304b56; }
  table.dataTable.compact tbody td { padding:11px 10px; border-bottom:1px solid #e4ebec; }
  table.dataTable.no-footer { border-bottom:0; }
  table.dataTable.hover tbody tr:hover { background-color:#f3f9f8; }
  table.dataTable .number { text-align:right; white-space:nowrap; }
  table.dataTable td:nth-child(3) { font-weight:600; }
  .cause-name { min-width:185px; max-width:315px; }
  .code { color:var(--teal); font:600 12.5px Consolas,monospace; margin-right:11px; }
  .bar-column { width:14%; min-width:85px; }
  .bar-track { position:relative; height:10px; background:#edf3f3; border-radius:2px; }
  .bar-track i,.bar-track b { position:absolute; top:0; height:100%; border-radius:2px; }
  .bar-track b { width:1px; background:#99aeaf; }
  .gain { background:#19877d; } .loss { background:#c45b36; }
  .dataTables_wrapper .dataTables_filter { margin-bottom:12px; }
  .dataTables_wrapper .dataTables_filter input { padding:5px 8px; border-color:#bfd0d3; }
  .manuscript .form-group { max-width:540px; }
  .manuscript { scroll-margin-top:18px; }
  .manuscript table.dataTable.compact tbody td { white-space:nowrap; font-weight:400; }
  .shiny-output-error-validation { padding:12px 0; color:#904021; }
  @media(max-width:780px) {
    .container-fluid { padding:0 13px 24px; } .nav-tabs { gap:18px; }
    .nav-tabs > li > a,.nav-tabs > li.active > a { font-size:14px; }
    .filters { gap:12px; margin:15px 0; }
    .filters > *,.filters > :first-child,.filters > :nth-child(4) { flex:1 1 43%; }
    .summary-strip,.report { padding:16px; } .summary-strip .place { flex-basis:100%; }
    .metric { padding-left:0; border:0; flex-basis:43%; }
    .metric strong { font-size:16px; } .report-heading { flex-wrap:wrap; }
    h2 { font-size:19px; }
  }
"

ui <- fluidPage(
  title = "Life expectancy by cause of death",
  tags$head(tags$style(HTML(app_css))),
  tags$h1(id = "explorer", "Life expectancy by cause of death"),
  tabsetPanel(
    id = "analysis", selected = "short",
    tabPanel("Short list", value = "short", analysis_ui("short")),
    tabPanel("Intermediate list", value = "intermediate", analysis_ui("intermediate")),
    tabPanel("US analysis", value = "usa", analysis_ui("usa"))
  )
)

server <- function(input, output, session) {
  analysis_server("short")
  analysis_server("intermediate")
  analysis_server("usa")
}

app <- shinyApp(ui, server)
if (sys.nframe() == 0L) runApp(app) else app
