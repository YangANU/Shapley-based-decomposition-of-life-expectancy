library(shiny)
library(ggplot2)
library(DT)

# ── Constants ─────────────────────────────────────────────────────────────────
COUNTS_PATH <- "E:/Dropbox/Working projects/Shapely value/Project 4/Data/Short list/USA_d_short_idr.csv"
RATES_PATH  <- "E:/Dropbox/Working projects/Shapely value/Project 4/Data/Short list/USA_m_short_idr.csv"
T0 <- 1979L; T1 <- 2019L

D_COLS <- c("d0","d1","d5","d10","d15","d20","d25","d30","d35","d40",
            "d45","d50","d55","d60","d65","d70","d75","d80","d85p")
M_COLS <- c("m0","m1","m5","m10","m15","m20","m25","m30","m35","m40",
            "m45","m50","m55","m60","m65","m70","m75","m80","m85p")
AGE_COLS <- D_COLS   # kept for backward compat in make_mat default
N_AGE      <- 19L
AGE_LABELS <- c("0","1-4","5-9","10-14","15-19","20-24","25-29","30-34",
                "35-39","40-44","45-49","50-54","55-59","60-64","65-69",
                "70-74","75-79","80-84","85+")
NW <- c(1, 4, rep(5, 16))   # interval widths (last open handled separately)

CAUSES <- paste0("S", sprintf("%03d", 1:16))
CAUSE_NAMES <- c(
  "Certain infectious diseases",
  "Neoplasms",
  "Diseases of the blood and blood-forming organs",
  "Endocrine, nutritional & metabolic diseases",
  "Mental & behavioural disorders",
  "Diseases of the nervous system & sense organs",
  "Heart diseases",
  "Cerebrovascular diseases",
  "Other & unspecified circulatory disorders",
  "Acute respiratory diseases",
  "Other respiratory diseases",
  "Diseases of the digestive system",
  "Skin & musculoskeletal diseases",
  "Genitourinary diseases & maternal conditions",
  "Perinatal conditions & congenital malformations",
  "External causes"
)

COL_BLUE   <- "#2E75B6"
COL_DARK   <- "#1F4E79"
COL_LIGHT  <- "#D5E8F0"
COL_RED    <- "#C00000"
COL_GREY   <- "#F2F2F2"
COL_AMBER  <- "#F9A825"

# ── Data loading ──────────────────────────────────────────────────────────────
d_raw <- read.csv(COUNTS_PATH, stringsAsFactors = FALSE)
m_raw <- read.csv(RATES_PATH,  stringsAsFactors = FALSE)

make_mat <- function(df, sex_val, cause_val, cols = D_COLS) {
  sub <- df[df$sex == sex_val & df$cause == cause_val, ]
  as.matrix(sub[order(sub$year), cols])
}

# ── Life table ────────────────────────────────────────────────────────────────
lt_fn <- function(mx) {
  ax        <- NW / 2
  ax[1]     <- if (mx[1] >= 0.107) 0.330 else 0.045 + 2.684 * mx[1]
  qx_cl     <- NW * mx[1:(N_AGE - 1)] / (1 + (NW - ax[1:(N_AGE - 1)]) * mx[1:(N_AGE - 1)])
  qx        <- c(pmin(qx_cl, 1), 1)
  lx        <- cumprod(c(1, 1 - qx[-N_AGE]))
  dx        <- lx * qx
  Lx        <- numeric(N_AGE)
  for (i in seq_len(N_AGE - 1)) Lx[i] <- NW[i] * lx[i + 1] + ax[i] * dx[i]
  Lx[N_AGE] <- lx[N_AGE] / mx[N_AGE]
  Tx        <- rev(cumsum(rev(Lx)))
  ex        <- Tx / lx
  list(lx = lx, Lx = Lx, Tx = Tx, ex = ex)
}

# ── Andreev-Shkolnikov midpoint decomposition of Δe₀ by age ──────────────────
# Formula: δ(x) = ½[(lx⁰+lx¹)(ex¹-ex⁰) - (lx+n⁰+lx+n¹)(ex+n¹-ex+n⁰)]
# Telescopes exactly to e0¹-e0⁰ regardless of age schedule.
arriaga_fn <- function(lt0, lt1) {
  delta <- numeric(N_AGE)
  for (i in seq_len(N_AGE - 1)) {
    delta[i] <- 0.5 * (
      (lt0$lx[i]     + lt1$lx[i])     * (lt1$ex[i]     - lt0$ex[i])     -
      (lt0$lx[i + 1] + lt1$lx[i + 1]) * (lt1$ex[i + 1] - lt0$ex[i + 1])
    )
  }
  delta[N_AGE] <- 0.5 * (lt0$lx[N_AGE] + lt1$lx[N_AGE]) *
                         (lt1$ex[N_AGE] - lt0$ex[N_AGE])
  delta
}

# ── Pre-compute all quantities for a given sex ────────────────────────────────
compute_sex_data <- function(sex_val) {
  if (sex_val == 3L) {
    # Constraint B: derive total rates from sex 1 + sex 2
    d1 <- make_mat(d_raw, 1L, "S000"); m1 <- make_mat(m_raw, 1L, "S000", M_COLS) / 1e6
    d2 <- make_mat(d_raw, 2L, "S000"); m2 <- make_mat(m_raw, 2L, "S000", M_COLS) / 1e6
    E1 <- d1 / m1; E1[!is.finite(E1)] <- 0
    E2 <- d2 / m2; E2[!is.finite(E2)] <- 0
    E  <- E1 + E2
    d_all <- d1 + d2
    m_all <- d_all / E; m_all[!is.finite(m_all)] <- 0
    mc_raw <- lapply(CAUSES, function(cc) {
      dc <- make_mat(d_raw, 1L, cc) + make_mat(d_raw, 2L, cc)
      r  <- dc / E; r[!is.finite(r)] <- 0; r
    })
  } else {
    m_all <- make_mat(m_raw, sex_val, "S000", M_COLS) / 1e6
    d_all <- make_mat(d_raw, sex_val, "S000")
    E     <- d_all / m_all; E[!is.finite(E)] <- 0
    mc_raw <- lapply(CAUSES, function(cc) {
      dc <- make_mat(d_raw, sex_val, cc)
      r  <- dc / E; r[!is.finite(r)] <- 0; r
    })
  }
  names(mc_raw) <- CAUSES

  # Row indices for T0..T1
  ref_sub <- d_raw[d_raw$sex == ifelse(sex_val == 3L, 1L, sex_val) &
                     d_raw$cause == "S000", ]
  yrs     <- sort(ref_sub$year)
  idx     <- which(yrs >= T0 & yrs <= T1)
  nT      <- length(idx)

  m_all_sub <- m_all[idx, ]
  mc_sub    <- lapply(mc_raw, function(m) m[idx, ])

  # Cumulative cause-specific improvements A_c(x)  [N_AGE × M matrix]
  A_mat <- matrix(0, N_AGE, length(CAUSES), dimnames = list(AGE_LABELS, CAUSES))

  for (t in 2:nT) {
    prev_all <- m_all_sub[t - 1L, ]
    curr_all <- m_all_sub[t, ]
    ok       <- prev_all > 0 & curr_all > 0
    I_all    <- numeric(N_AGE)
    I_all[ok] <- -log(curr_all[ok] / prev_all[ok])

    for (ci in seq_along(CAUSES)) {
      prev_c         <- mc_sub[[CAUSES[ci]]][t - 1L, ]
      share          <- numeric(N_AGE)
      share[ok]      <- prev_c[ok] / prev_all[ok]
      A_mat[, ci]   <- A_mat[, ci] + share * I_all
    }
  }

  # Life tables at T0 and T1
  lt0      <- lt_fn(m_all_sub[1L, ])
  lt1      <- lt_fn(m_all_sub[nT, ])
  delta    <- arriaga_fn(lt0, lt1)

  # Cause-specific rates at T0 and T1 for display  [N_AGE × M]
  mc_t0 <- sapply(CAUSES, function(cc) mc_sub[[cc]][1L, ])
  mc_t1 <- sapply(CAUSES, function(cc) mc_sub[[cc]][nT, ])

  list(
    A_mat     = A_mat,
    delta     = delta,
    delta_e0  = sum(delta),
    e0_t0     = lt0$ex[1],
    e0_t1     = lt1$ex[1],
    mc_t0     = mc_t0,
    mc_t1     = mc_t1,
    m_all_t0  = m_all_sub[1L, ],
    m_all_t1  = m_all_sub[nT, ]
  )
}

# Pre-compute at startup (fast: no 65,536-coalition sweep needed here)
message("Loading data for all sex groups...")
sex_data <- list(
  "1" = compute_sex_data(1L),
  "2" = compute_sex_data(2L),
  "3" = compute_sex_data(3L)
)
message("Ready.")

# ── Shared CSS ────────────────────────────────────────────────────────────────
app_css <- "
  body { font-family: Arial, Helvetica, sans-serif; background: #f8f9fa; }
  .app-header {
    background: linear-gradient(135deg, #1F4E79 0%, #2E75B6 100%);
    color: white; padding: 16px 22px 12px; border-radius: 6px;
    margin-bottom: 18px;
  }
  .app-header h3 { margin: 0 0 4px; font-size: 1.25em; }
  .app-header p  { margin: 0; opacity: .85; font-size: .88em; }

  .kpi-card {
    background: white; border-radius: 6px; padding: 12px 16px;
    box-shadow: 0 1px 4px rgba(0,0,0,.10);
    border-left: 4px solid #2E75B6; height: 90px;
  }
  .kpi-card.amber { border-left-color: #F9A825; }
  .kpi-card.green { border-left-color: #2E7D32; }
  .kpi-card h5 { margin: 0 0 6px; font-size: .8em; color: #595959; text-transform: uppercase; letter-spacing: .04em; }
  .kpi-value   { font-size: 1.45em; font-weight: bold; color: #1F4E79; line-height: 1.1; }
  .kpi-sub     { font-size: .78em; color: #757575; margin-top: 3px; }

  .section-head {
    color: #1F4E79; font-weight: bold; font-size: 1em;
    border-bottom: 2px solid #2E75B6; padding-bottom: 4px;
    margin: 18px 0 10px;
  }
  .sidebar-box {
    background: white; border-radius: 6px; padding: 16px;
    box-shadow: 0 1px 4px rgba(0,0,0,.08);
  }
  .sidebar-label { font-size: .8em; color: #595959; margin-top: 12px; text-align: center; line-height: 1.4; }
  .dt-body-right { text-align: right !important; }
  .total-row td  { font-weight: bold !important; background: #D5E8F0 !important; }
"

# ── UI ────────────────────────────────────────────────────────────────────────
ui <- fluidPage(
  title = "Shapley Decomposition — Age-Specific Results",
  tags$head(tags$style(HTML(app_css))),

  # Header banner
  div(class = "app-header",
    tags$h3("Shapley-Based Decomposition of Life Expectancy — Age-Specific Results"),
    tags$p("USA · 1979–2019 · Cause-of-death contributions attributed to selected age group via Arriaga decomposition")
  ),

  sidebarLayout(
    # ── Sidebar ──────────────────────────────────────────────────────────────
    sidebarPanel(
      width = 3,
      div(class = "sidebar-box",
        div(class = "section-head", "\U0001F50D Filters"),

        tags$label("Sex", style = "font-weight:bold; font-size:.9em; color:#1F4E79;"),
        radioButtons(
          "sex", label = NULL,
          choices = c("Male (sex = 1)"   = "1",
                      "Female (sex = 2)" = "2",
                      "Total (sex = 3)"  = "3"),
          selected = "1"
        ),

        hr(style = "margin: 12px 0;"),

        tags$label("Age Group", style = "font-weight:bold; font-size:.9em; color:#1F4E79;"),
        selectInput(
          "age_idx", label = NULL,
          choices  = setNames(as.character(seq_len(N_AGE)), AGE_LABELS),
          selected = "8"   # default: 35-39
        ),

        hr(style = "margin: 12px 0;"),

        div(class = "sidebar-label",
          "Each row shows how much of the selected age group’s life-expectancy ",
          "gain is attributed to each cause. Contributions sum to the age group’s ",
          "total Arriaga weight."
        )
      )
    ),

    # ── Main panel ────────────────────────────────────────────────────────────
    mainPanel(
      width = 9,

      # KPI row
      fluidRow(
        column(4,
          div(class = "kpi-card",
            tags$h5("Life Expectancy at Birth (e₀)"),
            div(class = "kpi-value", textOutput("kpi_e0", inline = TRUE)),
            div(class = "kpi-sub",   textOutput("kpi_e0_sub", inline = TRUE))
          )
        ),
        column(4,
          div(class = "kpi-card amber",
            tags$h5("Age Group Arriaga Contribution"),
            div(class = "kpi-value", textOutput("kpi_age", inline = TRUE)),
            div(class = "kpi-sub",   textOutput("kpi_age_sub", inline = TRUE))
          )
        ),
        column(4,
          div(class = "kpi-card green",
            tags$h5("Total Δe₀  (all ages, 1979–2019)"),
            div(class = "kpi-value", textOutput("kpi_total", inline = TRUE)),
            div(class = "kpi-sub",   textOutput("kpi_total_sub", inline = TRUE))
          )
        )
      ),

      # Table
      div(class = "section-head",
          "\U0001F4CA Cause-Specific Contributions at Selected Age Group",
          tags$small(style = "color:#595959; font-weight:normal; font-size:.85em;",
                     " (analogous to Table 2 but restricted to the selected age via Arriaga decomposition)")),
      DTOutput("main_table"),
      tags$p(style = "font-size:.78em; color:#757575; margin-top:4px;",
             "Rates per 100,000 person-years. Δe₀ contribution = ",
             "Arriaga age weight × cause share in cumulative log-mortality improvement. ",
             "Negative values indicate mortality worsened for that cause over the period."),

      # Chart
      div(class = "section-head",
          "\U0001F4C8 Δe₀ Contribution by Cause — Selected Age Group"),
      plotOutput("bar_chart", height = "400px")
    )
  )
)

# ── Server ────────────────────────────────────────────────────────────────────
server <- function(input, output, session) {

  sel  <- reactive({ sex_data[[input$sex]] })
  ai   <- reactive({ as.integer(input$age_idx) })
  age_label <- reactive({ AGE_LABELS[ai()] })

  sex_label <- reactive({
    c("1" = "Male", "2" = "Female", "3" = "Total")[input$sex]
  })

  # ── KPI outputs ─────────────────────────────────────────────────────────────
  output$kpi_e0 <- renderText({
    d <- sel()
    sprintf("%.2f → %.2f yr", d$e0_t0, d$e0_t1)
  })
  output$kpi_e0_sub <- renderText({
    sprintf("%s · %d → %d", sex_label(), T0, T1)
  })

  output$kpi_age <- renderText({
    d <- sel(); i <- ai()
    sprintf("%.4f yr", d$delta[i])
  })
  output$kpi_age_sub <- renderText({
    d <- sel(); i <- ai()
    sprintf("Age %s · %.1f%% of Δe₀",
            age_label(), 100 * d$delta[i] / d$delta_e0)
  })

  output$kpi_total <- renderText({
    sprintf("%.4f yr", sel()$delta_e0)
  })
  output$kpi_total_sub <- renderText({
    d <- sel()
    sprintf("%s · %.2f → %.2f yr", sex_label(), d$e0_t0, d$e0_t1)
  })

  # ── Reactive table data ──────────────────────────────────────────────────────
  tbl_data <- reactive({
    d       <- sel()
    i       <- ai()
    A_age   <- d$A_mat[i, ]          # length 16
    A_total <- sum(A_age)
    delta_x <- d$delta[i]
    delta_0 <- d$delta_e0

    share       <- if (abs(A_total) > 1e-12) A_age / A_total else rep(0, length(CAUSES))
    contrib_yr  <- share * delta_x
    contrib_pct <- if (abs(delta_0) > 1e-12) 100 * contrib_yr / delta_0 else rep(0, length(CAUSES))

    data.frame(
      Cause       = CAUSES,
      Name        = CAUSE_NAMES,
      m_t0        = round(d$mc_t0[i, ] * 1e5, 3),
      m_t1        = round(d$mc_t1[i, ] * 1e5, 3),
      A_c         = round(A_age, 6),
      age_share   = round(100 * share, 2),
      contrib_yr  = round(contrib_yr, 4),
      contrib_pct = round(contrib_pct, 2),
      stringsAsFactors = FALSE
    )
  })

  # ── DataTable ───────────────────────────────────────────────────────────────
  output$main_table <- renderDT({
    df      <- tbl_data()
    d       <- sel(); i <- ai()
    A_total <- sum(d$A_mat[i, ])

    # Total row
    tot <- data.frame(
      Cause       = "TOTAL",
      Name        = "—",
      m_t0        = round(d$m_all_t0[i] * 1e5, 3),
      m_t1        = round(d$m_all_t1[i] * 1e5, 3),
      A_c         = round(A_total, 6),
      age_share   = 100.00,
      contrib_yr  = round(d$delta[i], 4),
      contrib_pct = round(100 * d$delta[i] / d$delta_e0, 2),
      stringsAsFactors = FALSE
    )
    df_full <- rbind(df, tot)
    n       <- nrow(df_full)

    # Display column names
    colnames(df_full) <- c(
      "Cause", "Cause Name",
      sprintf("Rate %d\n(/100k)", T0),
      sprintf("Rate %d\n(/100k)", T1),
      "Aᶜ(x)",
      "Age Share (%)",
      "Δe₀ Contrib. (yr)",
      "% of Δe₀"
    )

    datatable(
      df_full,
      rownames = FALSE,
      class    = "stripe compact hover",
      options  = list(
        dom         = "t",
        pageLength  = 20,
        ordering    = TRUE,
        scrollX     = FALSE,
        columnDefs  = list(
          list(className = "dt-center", targets = 0),
          list(className = "dt-right",  targets = 2:7),
          list(width = "220px", targets = 1)
        )
      )
    ) |>
      formatStyle(
        "Δe₀ Contrib. (yr)",
        color = styleInterval(c(-1e-9, 1e-9),
                              c(COL_RED, "black", COL_BLUE)),
        fontWeight = "bold"
      ) |>
      formatStyle(
        "Cause",
        fontWeight = "bold", color = COL_DARK
      ) |>
      formatStyle(
        columns    = names(df_full),
        valueColumns = "Cause",
        target     = "row",
        backgroundColor = styleEqual("TOTAL", COL_LIGHT),
        fontWeight      = styleEqual("TOTAL", "bold")
      )
  }, server = FALSE)

  # ── Bar chart ────────────────────────────────────────────────────────────────
  output$bar_chart <- renderPlot({
    df   <- tbl_data()
    df   <- df[order(df$contrib_yr), ]   # ascending so largest is at top after coord_flip
    df$label <- paste0(df$Cause, "  ", df$Name)
    df$label <- factor(df$label, levels = df$label)
    df$fill  <- ifelse(df$contrib_yr >= 0, COL_BLUE, COL_RED)
    df$alpha <- ifelse(abs(df$contrib_yr) < 1e-6, 0.3, 1)

    x_lim <- max(abs(df$contrib_yr), na.rm = TRUE) * 1.25
    if (x_lim < 1e-9) x_lim <- 1

    ggplot(df, aes(x = label, y = contrib_yr, fill = fill, alpha = alpha)) +
      geom_col(width = 0.68) +
      geom_text(
        aes(label = sprintf("%.4f yr", contrib_yr),
            hjust = ifelse(contrib_yr >= 0, -0.08, 1.08)),
        size = 3.2, color = "#333333", fontface = "bold"
      ) +
      geom_hline(yintercept = 0, linewidth = 0.5, color = "#757575") +
      coord_flip(clip = "off") +
      scale_fill_identity() +
      scale_alpha_identity() +
      scale_y_continuous(
        limits   = c(-x_lim, x_lim),
        expand   = expansion(mult = c(0.02, 0.12)),
        labels   = function(x) sprintf("%.3f", x)
      ) +
      labs(
        x     = NULL,
        y     = "Δe₀ contribution (years)",
        title = sprintf(
          "Age group %s — %s — cause-specific contributions to Δe₀",
          age_label(), sex_label()
        ),
        subtitle = sprintf(
          "Age Arriaga weight: %.4f yr  |  Total Δe₀: %.4f yr  |  Period: %d–%d",
          sel()$delta[ai()], sel()$delta_e0, T0, T1
        )
      ) +
      theme_minimal(base_size = 12, base_family = "sans") +
      theme(
        plot.title    = element_text(color = COL_DARK, face = "bold", size = 12.5),
        plot.subtitle = element_text(color = "#595959", size = 9.5),
        axis.text.y   = element_text(color = COL_DARK, size = 9.5, face = "bold"),
        axis.text.x   = element_text(color = "#595959", size = 9),
        axis.title.x  = element_text(color = "#595959", size = 10),
        panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_line(color = "#E0E0E0"),
        plot.margin   = margin(8, 40, 8, 4)
      )
  })
}

shinyApp(ui, server)
