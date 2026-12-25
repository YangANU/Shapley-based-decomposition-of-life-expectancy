########################################################################################
# Tables 1-13 of Shapley_le_decomp.pdf. Run from the repository root after
# stages 2-5. Ages, windows, sex codes and cause codes follow the HCD files.
#
# Each table is written as a CSV, with the paper's displayed precision.
# Supporting CSVs give the endpoint Arriaga comparisons and MC coverage.
########################################################################################

rank_agreement <- function(data, first, second) {
  groups <- split(data, interaction(data$country, data$sex, drop = TRUE))
  do.call(rbind, lapply(groups, function(x) {
    a <- head(x$cause[order(-x[[first]], x$cause)], 3)
    b <- head(x$cause[order(-x[[second]], x$cause)], 3)
    data.frame(country = x$country[1], sex = x$sex[1],
               shapley_leader = a[1], comparison_leader = b[1],
               leader_agrees = a[1] == b[1], same_order = identical(a, b),
               overlap = length(intersect(a, b)))
  }))
}

short_list_tables <- function(shapley, arriaga, labels, window) {
  keys <- c("country", "sex", "cause")
  stopifnot(all(arriaga$method == "endpoint"))
  x <- merge(shapley, arriaga[c(keys, "arriaga_yrs")], by = keys)
  stopifnot(nrow(x) == 18L * 3L * 16L, !anyDuplicated(x[keys]))
  total <- x[x$sex == 3L, ]
  coverage <- unique(total[c("country", "country_name", "t0", "t1", "n_years")])
  coverage$country_name[coverage$country == "USA"] <- "United States"
  # Country order follows total-population life-expectancy change within window.
  t3 <- coverage
  for (sex_id in 1:3) {
    rows <- unique(x[x$sex == sex_id, c("country", "delta_e0")])
    col <- c("male", "female", "total")[sex_id]
    t3[[col]] <- rows$delta_e0[match(t3$country, rows$country)]
  }
  selected <- c(neoplasms = "S002", heart = "S007", external = "S016")
  for (cause_name in names(selected)) {
    rows <- total[total$cause == selected[[cause_name]], ]
    rows <- rows[match(t3$country, rows$country), ]
    t3[[paste0(cause_name, "_shapley")]] <- rows$shapley_yrs
    t3[[paste0(cause_name, "_arriaga")]] <- rows$arriaga_yrs
  }
  t3 <- t3[order(-t3$total), ]
  t3$window <- window
  values <- c("male", "female", "total", paste0(names(selected), "_shapley"),
              paste0(names(selected), "_arriaga"))
  mean_row <- t3[1, ]
  mean_row[c("country", "t0", "t1", "n_years")] <- NA
  mean_row$country_name <- "Mean"
  mean_row[values] <- as.list(colMeans(t3[values]))
  t3 <- rbind(t3, mean_row)

  top <- do.call(rbind, lapply(split(total, total$country), function(rows) {
    rows <- head(rows[order(-rows$shapley_yrs, rows$cause), ], 3)
    rows$rank <- seq_len(nrow(rows))
    rows
  }))
  top <- top[order(match(top$country, t3$country), top$rank), ]
  top$country_name <- t3$country_name[match(top$country, t3$country)]
  top$cause_name <- unname(labels[top$cause])
  top$window <- window

  agreement <- rank_agreement(x, "shapley_yrs", "arriaga_yrs")
  agreement$window <- window
  by_sign <- sign(x$shapley_yrs) == sign(x$arriaga_yrs)
  diagnostics <- data.frame(
    window, cells = nrow(x), same_sign_percent = 100 * mean(by_sign),
    positive_shapley_negative_arriaga = sum(x$shapley_yrs > 0 & x$arriaga_yrs < 0),
    negative_shapley_positive_arriaga = sum(x$shapley_yrs < 0 & x$arriaga_yrs > 0),
    negative_shapley = sum(x$shapley_yrs < 0),
    same_leading_cause = sum(agreement$leader_agrees),
    same_leading_cause_total = sum(agreement$leader_agrees[agreement$sex == 3]),
    at_least_two_common_top_three_total = sum(agreement$overlap[agreement$sex == 3] >= 2)
  )
  t3[values] <- lapply(t3[values], round, 2)
  list(coverage = coverage, comparison = t3, top = top, total = total,
       agreement = agreement, diagnostics = diagnostics)
}

permutation_table <- function(mc, keys, by, labels) {
  rows <- mc[mc$B == 1000, ]
  # Carry the exact-result table's country/cause order through the join.
  keys$row_order <- seq_len(nrow(keys))
  rows <- merge(keys, rows, by = by)
  stopifnot(nrow(rows) == nrow(keys))
  rows <- rows[order(rows$row_order), ]
  rows$cause_name <- unname(labels[rows$cause])
  rows$se_thousandths <- round(1000 * rows$mc_se, 2)
  rounded <- c("exact", "mc_est", "ci_lo", "ci_hi")
  rows[rounded] <- lapply(rows[rounded], round, 4)
  rows[c("country", "sex_label", intersect("rank", names(rows)), "cause", "cause_name",
         "B", "exact", "mc_est", "se_thousandths", "ci_lo", "ci_hi")]
}

grouped_agreement <- function(comparison, window) {
  deviation <- abs(comparison$diff_B)
  order_check <- rank_agreement(comparison, "short_yrs", "interm56_yrs")
  agreement <- data.frame(
    window, comparisons = length(deviation), decompositions = nrow(order_check),
    median_abs_deviation = median(deviation), mean_abs_deviation = mean(deviation),
    p90_abs_deviation = unname(quantile(deviation, .90)),
    p99_abs_deviation = unname(quantile(deviation, .99)),
    max_abs_deviation = max(deviation),
    same_sign = sum(sign(comparison$short_yrs) == sign(comparison$interm56_yrs)),
    same_largest = sum(order_check$leader_agrees),
    same_ordered_top_three = sum(order_check$same_order)
  )
  yr_columns <- grep("deviation$", names(agreement))
  agreement[yr_columns] <- lapply(agreement[yr_columns], round, 4)
  agreement
}

write_manuscript_tables <- function(output_dir = Sys.getenv("SHAPLEY_OUTPUT_DIR", "output"),
                                    metadata_dir = "metadata") {
  input <- function(name) read.csv(file.path(output_dir, paste0(name, ".csv")),
                                   stringsAsFactors = FALSE)
  out <- file.path(output_dir, "tables")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_table <- function(name, data) {
    write.csv(data, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
  }
  short <- read.csv(file.path(metadata_dir, "short_causes.csv"), stringsAsFactors = FALSE)
  intermediate <- read.csv(file.path(metadata_dir, "intermediate_causes.csv"), stringsAsFactors = FALSE)
  stopifnot(identical(short$cause, sprintf("S%03d", 1:16)),
            identical(intermediate$icause, sprintf("I%03d", 1:56)),
            all(intermediate$group %in% short$cause))
  labels <- setNames(short$short_label, short$cause)
  tags <- c("fullwindow", "2001_2013")
  results <- list()
  mc <- list()
  appendix <- list()
  for (tag in tags) {
    results[[tag]] <- short_list_tables(
      input(paste0("shapley_short_idr_allcountries_", tag)),
      input(paste0("arriaga_short_idr_allcountries_", tag)), labels, tag)
    mc[[tag]] <- input(paste0("shapley_mc_uncertainty_", tag))
    appendix[[tag]] <- input(paste0("comparison_interm_vs_short_", tag))
  }
  collect <- function(name) do.call(rbind, lapply(results, "[[", name))
  coverage <- results$fullwindow$coverage
  save_table("table_01_short_causes", short[c("cause", "cause_name", "icd10")])
  save_table("table_02_coverage", coverage[order(coverage$country), ])
  t3 <- collect("comparison")
  save_table("table_03_life_expectancy", t3[c("window", setdiff(names(t3), "window"))])
  top <- collect("top")
  top$delta_e0 <- round(top$delta_e0, 2)
  top$shapley_yrs <- round(top$shapley_yrs, 2)
  save_table("table_04_leading_causes", top[c("window", "country", "country_name", "delta_e0",
                                               "rank", "cause", "cause_name", "shapley_yrs")])

  common <- results[["2001_2013"]]$total
  distrib <- do.call(rbind, lapply(split(common, common$cause), function(rows) {
    yrs <- rows$shapley_yrs
    data.frame(cause = rows$cause[1], cause_name = unname(labels[rows$cause[1]]),
               mean_yrs = mean(yrs), median_yrs = median(yrs), min_yrs = min(yrs),
               max_yrs = max(yrs), average_share_pct = mean(rows$shapley_pct))
  }))
  distrib <- distrib[order(-distrib$average_share_pct), ]
  distrib[3:6] <- lapply(distrib[3:6], round, 3)
  distrib$average_share_pct <- round(distrib$average_share_pct, 1)
  save_table("table_05_distribution", distrib)
  for (i in seq_along(tags)) {
    tag <- tags[i]
    keys <- results[[tag]]$top[c("country", "sex", "cause", "rank")]
    save_table(c("table_06_mc_full", "table_07_mc_common")[i],
               permutation_table(mc[[tag]], keys, c("country", "sex", "cause"), labels))
  }

  us <- input("shapley_results_idr_all_sex_1979_2019")
  total <- us[us$sex == 3, ]
  cause_order <- total$cause[order(-total$shapley_yrs)]
  us <- us[order(us$sex, match(us$cause, cause_order)), ]
  t8 <- data.frame(cause = c(cause_order, "TOTAL"),
                   cause_name = c(unname(labels[cause_order]), "Change in life expectancy"))
  t13 <- data.frame(cause = c(short$cause, "TOTAL"),
                    cause_name = c(short$short_label, "Change in life expectancy"))
  us_grouped <- input("USA_1979_2019_interm_vs_short")
  for (sex_id in 1:3) {
    name <- c("male", "female", "total")[sex_id]
    rows <- us[us$sex == sex_id, ]
    t8[[paste0(name, "_yrs")]] <- c(rows$shapley_yrs, unique(rows$delta_e0))
    t8[[paste0(name, "_pct")]] <- c(rows$shapley_pct, 100)
    comp <- us_grouped[us_grouped$sex == sex_id, ]
    comp <- comp[match(short$cause, comp$cause), ]
    t13[[paste0(name, "_short")]] <- c(comp$pub_yrs, unique(comp$pub_delta))
    total_dev <- unique(comp$B_delta - comp$pub_delta)
    t13[[paste0(name, "_dev_thousandths")]] <- round(1000 * c(comp$dB, total_dev), 1)
  }
  save_table("table_08_us_shapley", t8)
  save_table("table_09_us_mc", permutation_table(
    input("shapley_mc_uncertainty_USA_1979_2019"), us[c("sex", "cause")], c("sex", "cause"), labels))
  save_table("table_10_intermediate_causes", intermediate)

  t11 <- do.call(rbind, lapply(tags, function(tag) grouped_agreement(appendix[[tag]], tag)))
  save_table("table_11_partition_agreement", t11)
  t12 <- coverage[c("country", "country_name")]
  for (tag in tags) {
    maximum <- tapply(abs(appendix[[tag]]$diff_B), appendix[[tag]]$country, max)
    t12[[paste0("max_abs_deviation_", tag)]] <- round(unname(maximum[t12$country]), 4)
  }
  save_table("table_12_deviation_by_country", t12[order(-t12$max_abs_deviation_fullwindow), ])
  save_table("table_13_us_partition", t13)

  save_table("arriaga_rank_agreement", collect("agreement"))
  save_table("arriaga_comparison_summary", collect("diagnostics"))
  all_mc <- do.call(rbind, mc)
  coverage_mc <- do.call(rbind, lapply(split(all_mc, all_mc$B), function(rows) {
    data.frame(B = rows$B[1], cells = nrow(rows), covered = sum(rows$covered),
               coverage_pct = 100 * mean(rows$covered), max_efficiency_error = max(rows$eff_err))
  }))
  save_table("mc_coverage", coverage_mc)
  message("Wrote manuscript Tables 1-13 and supporting comparisons to ", out)
  invisible(out)
}

if (sys.nframe() == 0L) write_manuscript_tables()
