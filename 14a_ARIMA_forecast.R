###############################################################################
##  ARIMA FORECASTING TO 2050 — COMPLETE CORRECTED SCRIPT  (v2)
##  Standalone. Replaces both code.R and ARIMA_forecast_COMPLETE.R.
##
##  CHANGES IN v2
##    - COVID_STRATEGY is now "truncate": the model trains on 1990-2019 only,
##      so the 2020-2021 dip and the 2022-2023 rebound cannot drive the trend.
##      In v1 ("dummy") the rebound was NOT flagged and the model extrapolated
##      it, producing 7 false reversals in which COPD — declining for 30 years —
##      was forecast to RISE ~20% by 2050 in Global / Middle / High-middle SDI,
##      consistently across DALYs, Deaths and Incidence.
##    - 2020-2023 observed values are now held out and reported as an
##      OUT-OF-SAMPLE CHECK (section 5). This is reportable in the supplement.
##    - y-axis label: "per 100,000" with a comma, and proper measure names
##      (v1 printed "Age-standardised dalys rate" because of tolower()).
##    - macOS paths.
##
##  CARRIED OVER FROM v1
##    - lambda = 0: fitted on the LOG scale, back-transformed. Prediction
##      intervals cannot cross zero. The original code produced 31 forecast
##      rows with Lower_95 < 0, worst -2436 per 100,000.
##    - The same differencing order for every disease. The original forced
##      d = 1 for COPD only and let auto.arima run free for diabetes, which
##      is what drove the Diabetes / Low-middle DALYs path down to 694 by
##      2050 while Deaths, Incidence and Prevalence in the same stratum rose.
##    - No hard-coded axis limits anywhere.
###############################################################################

## ============================================================ 0. packages ==
need <- c("tidyverse", "forecast")
miss <- need[!need %in% rownames(installed.packages())]
if (length(miss)) {
  stop("Missing packages: ", paste(miss, collapse = ", "),
       '\nRun:  install.packages(c("', paste(miss, collapse = '","'),
       '"), type = "binary")')
}
suppressPackageStartupMessages({ library(tidyverse); library(forecast) })

## ============================================================ 1. settings ==
BASE      <- "."

## Deliberately NOT a recursive search: there are two copies of
## analysis_data/ on this machine (top level and 模块四/). A recursive search
## would silently pick one. Point at the intended copy explicitly.
DATA_PATH <- file.path(BASE, "raw_data", "analysis_data")
OUT_PATH  <- file.path(BASE, "output", "ARIMA")

stopifnot(dir.exists(DATA_PATH))
dir.create(OUT_PATH, recursive = TRUE, showWarnings = FALSE)
message("data:   ", DATA_PATH)
message("output: ", OUT_PATH)

SDI_LEVELS <- c("Global", "Low SDI", "Low-middle SDI",
                "Middle SDI", "High-middle SDI", "High SDI")
SEXES      <- c("Both")
END_YEAR   <- 2030

## ---- COVID handling. Whichever you use, state it in the Methods. ----------
##   "truncate" train on 1990-2019; 2020-2023 become an out-of-sample check
##   "dummy"    keep the full series, 2020-2021 as an indicator regressor
##   "none"     no adjustment (then declare it as a limitation)
COVID_STRATEGY <- "truncate"      ## <<<< CHANGE THIS LINE to switch strategy
TRAIN_END      <- 2019            ## only used when COVID_STRATEGY == "truncate"
COVID_YEARS    <- c(2020, 2021)   ## only used when COVID_STRATEGY == "dummy"

FORCE_D <- 1        # same for every disease; NULL lets auto.arima choose

## nice axis labels, keyed on the measure part of the filename
MEASURE_LABEL <- c(
  DALYs      = "Age-standardised DALY rate (per 100,000)",
  Deaths     = "Age-standardised mortality rate (per 100,000)",
  Incidence  = "Age-standardised incidence rate (per 100,000)",
  Prevalence = "Age-standardised prevalence rate (per 100,000)"
)

## ====================================================== 2. fit one series ==
fit_one <- function(data, disease_name, measure_name, sdi_level, sex_category) {

  d <- data %>%
    filter(age_name      == "Age-standardized",
           location_name == sdi_level,
           metric_name   == "Rate",
           sex_name      == sex_category) %>%
    arrange(year)

  if (nrow(d) == 0) {
    cat("    no data:", sdi_level, "-", sex_category, "\n"); return(NULL)
  }
  if (any(d$val <= 0, na.rm = TRUE)) {
    cat("    !! non-positive values, cannot fit on log scale:",
        sdi_level, "-", sex_category, "\n"); return(NULL)
  }

  yrs      <- d$year
  last_obs <- max(yrs)

  ## --- training window -------------------------------------------------
  if (COVID_STRATEGY == "truncate") {
    keep   <- yrs <= TRAIN_END
    y_fit  <- d$val[keep]; y0 <- min(yrs[keep])
    h_use  <- END_YEAR - TRAIN_END          # covers held-out years + future
    xr_fit <- NULL; xr_new <- NULL
  } else {
    y_fit  <- d$val; y0 <- min(yrs)
    h_use  <- END_YEAR - last_obs
    if (COVID_STRATEGY == "dummy") {
      xr_fit <- matrix(as.numeric(yrs %in% COVID_YEARS), ncol = 1,
                       dimnames = list(NULL, "covid"))
      xr_new <- matrix(0, nrow = h_use, ncol = 1,
                       dimnames = list(NULL, "covid"))
    } else { xr_fit <- NULL; xr_new <- NULL }
  }

  ts_data <- ts(y_fit, start = y0, frequency = 1)

  ## --- fit -------------------------------------------------------------
  ## auto.arima evaluates `xreg` via substitute(); a local variable is not
  ## visible in that environment even when NULL. So omit the argument entirely
  ## when there is no regressor.
  fit <- tryCatch({
    if (is.null(xr_fit)) {
      auto.arima(ts_data, d = FORCE_D,
                 lambda = 0, biasadj = TRUE,
                 stepwise = FALSE, approximation = FALSE)
    } else {
      auto.arima(ts_data, d = FORCE_D,
                 lambda = 0, biasadj = TRUE,
                 xreg = xr_fit,
                 stepwise = FALSE, approximation = FALSE)
    }
  }, error = function(e) {
    cat("    ARIMA failed:", sdi_level, "-", sex_category, ":", e$message, "\n")
    NULL })
  if (is.null(fit)) return(NULL)
  
  fc <- if (is.null(xr_new)) {
    forecast(fit, h = h_use, level = c(80, 95))
  } else {
    forecast(fit, h = h_use, xreg = xr_new, level = c(80, 95))
  }
  fc_df <- tibble(
    Year     = as.numeric(time(fc$mean)),
    Value    = as.numeric(fc$mean),
    Lower_80 = as.numeric(fc$lower[, 1]), Upper_80 = as.numeric(fc$upper[, 1]),
    Lower_95 = as.numeric(fc$lower[, 2]), Upper_95 = as.numeric(fc$upper[, 2])) %>%
    mutate(Type = "Forecast")

  hist_df <- tibble(Year = yrs, Value = d$val, Type = "Actual",
                    Lower_80 = NA_real_, Upper_80 = NA_real_,
                    Lower_95 = NA_real_, Upper_95 = NA_real_)

  out <- bind_rows(hist_df, fc_df) %>%
    mutate(Disease = disease_name, Measure = measure_name,
           SDI_Level = sdi_level, Sex = sex_category)

  ## --- out-of-sample check (truncate mode only) ------------------------
  holdout <- NULL
  if (COVID_STRATEGY == "truncate") {
    obs <- d %>% filter(year > TRAIN_END) %>% select(Year = year, obs = val)
    if (nrow(obs)) {
      holdout <- obs %>%
        left_join(fc_df %>% select(Year, pred = Value, Lower_95, Upper_95),
                  by = "Year") %>%
        mutate(Disease = disease_name, Measure = measure_name,
               SDI_Level = sdi_level, Sex = sex_category,
               abs_pct_err = 100 * abs(pred - obs) / obs,
               in_PI95     = obs >= Lower_95 & obs <= Upper_95)
    }
  }

  lb <- tryCatch(
    Box.test(residuals(fit), lag = 10, type = "Ljung-Box",
             fitdf = sum(fit$arma[c(1, 2)]))$p.value,
    error = function(e) NA_real_)

  diag <- tibble(Disease = disease_name, Measure = measure_name,
                 SDI_Level = sdi_level, Sex = sex_category,
                 model = sprintf("ARIMA(%d,%d,%d)", fit$arma[1], fit$arma[6], fit$arma[2]),
                 AICc = fit$aicc, ljung_p = lb)

  list(results = out, diag = diag, holdout = holdout)
}

## ===================================================== 3. loop all files ==
csv_files <- list.files(DATA_PATH, pattern = "\\.csv$", full.names = TRUE)
if (!length(csv_files)) stop("No CSV files found in ", DATA_PATH)
cat("\nFound", length(csv_files), "files:\n"); print(basename(csv_files))

all_results <- list(); all_diag <- list(); all_holdout <- list()

for (fp in csv_files) {
  base  <- tools::file_path_sans_ext(basename(fp))
  parts <- strsplit(base, "_")[[1]]
  if (length(parts) < 2) { cat("skipping:", base, "\n"); next }
  disease_name <- parts[1]                            # DALYs / Deaths / ...
  measure_name <- paste(parts[-1], collapse = "_")    # COPD / Diabetes

  cat("\n", disease_name, " - ", measure_name, "\n", sep = "")
  dat <- read_csv(fp, show_col_types = FALSE)

  for (sdi in SDI_LEVELS) for (sx in SEXES) {
    r <- fit_one(dat, disease_name, measure_name, sdi, sx)
    if (!is.null(r)) {
      key <- paste(disease_name, measure_name, gsub(" ", "_", sdi), sx, sep = "_")
      all_results[[key]] <- r$results
      all_diag[[key]]    <- r$diag
      if (!is.null(r$holdout)) all_holdout[[key]] <- r$holdout
    }
  }
}

all_forecast_results <- bind_rows(all_results)
model_diagnostics    <- bind_rows(all_diag)
holdout_results      <- bind_rows(all_holdout)

write_csv(all_forecast_results, file.path(OUT_PATH, "all_forecast_results_FIXED.csv"))
write_csv(model_diagnostics,    file.path(OUT_PATH, "model_diagnostics_FIXED.csv"))
if (nrow(holdout_results))
  write_csv(holdout_results,    file.path(OUT_PATH, "holdout_2020_2023.csv"))

## ======================================================= 4. VALIDATION ====
validate_forecasts <- function(res) {

  cat("\n================= FORECAST VALIDATION =================\n")

  fc  <- res %>% filter(Type == "Forecast")
  neg <- fc %>% filter(Lower_95 < 0 | Lower_80 < 0 | Value < 0)
  cat("\n[1] negative values or bounds:", nrow(neg), "\n")
  if (nrow(neg)) {
    print(as.data.frame(count(neg, Disease, Measure, SDI_Level)))
    cat("    -> log-scale fit not in effect. STOP.\n")
  } else cat("    OK\n")

  chk <- res %>%
    group_by(Disease, Measure, SDI_Level, Sex) %>%
    group_modify(~{
      a <- filter(.x, Type == "Actual"); f <- filter(.x, Type == "Forecast")
      slope <- if (nrow(a) < 10) NA_real_ else
        unname(coef(lm(Value ~ Year, data = tail(a, 10)))[2])
      tibble(hist_slope_10y = slope,
             last_obs = if (nrow(a)) tail(a$Value, 1) else NA_real_,
             end_fc   = if (nrow(f)) tail(f$Value, 1) else NA_real_)
    }) %>% ungroup() %>%
    mutate(pct_change = 100 * (end_fc - last_obs) / last_obs,
           reversal   = !is.na(hist_slope_10y) &
                        abs(hist_slope_10y) > 1e-6 &
                        sign(end_fc - last_obs) != sign(hist_slope_10y) &
                        abs(pct_change) > 10)

  rev <- filter(chk, reversal)
  cat("\n[2] forecasts reversing a >10% established 10-year trend:", nrow(rev), "\n")
  if (nrow(rev)) {
    print(as.data.frame(rev %>% select(Disease, Measure, SDI_Level,
                                       hist_slope_10y, last_obs, end_fc, pct_change)))
    cat("    -> inspect each by hand before using.\n")
  } else cat("    OK — no reversals\n")

  cat("\n[3] direction of change by measure within each stratum:\n")
  print(as.data.frame(
    chk %>% mutate(dir = ifelse(end_fc > last_obs, "up", "down")) %>%
      select(Measure, SDI_Level, Disease, dir) %>%
      pivot_wider(names_from = Disease, values_from = dir)))

  bad <- model_diagnostics %>% filter(!is.na(ljung_p), ljung_p < 0.05)
  cat("\n[4] Ljung-Box p < 0.05 (residual autocorrelation):", nrow(bad), "\n")
  if (nrow(bad)) print(as.data.frame(bad %>% select(Disease, Measure, SDI_Level, model, ljung_p)))

  cat("\n=======================================================\n")
  invisible(chk)
}
validation <- validate_forecasts(all_forecast_results)
write_csv(validation, file.path(OUT_PATH, "validation_summary.csv"))

## =========================================== 5. OUT-OF-SAMPLE CHECK =======
if (nrow(holdout_results)) {
  cat("\n=========== OUT-OF-SAMPLE CHECK, ", TRAIN_END + 1, "-2023 ===========\n", sep = "")
  s <- holdout_results %>%
    group_by(Disease, Measure, SDI_Level) %>%
    summarise(MAPE_pct = mean(abs_pct_err, na.rm = TRUE),
              cover95  = 100 * mean(in_PI95, na.rm = TRUE), .groups = "drop")
  print(as.data.frame(s %>% arrange(desc(MAPE_pct))), digits = 3)
  cat("\n  overall MAPE: ", round(mean(holdout_results$abs_pct_err, na.rm = TRUE), 2), "%",
      "   |  observed inside 95% PI: ",
      round(100 * mean(holdout_results$in_PI95, na.rm = TRUE), 1), "%\n", sep = "")
  cat("  (a high MAPE for 2020-2021 is expected and is the point:\n",
      "   it quantifies the pandemic deviation from the pre-2020 trend)\n", sep = "")
  write_csv(s, file.path(OUT_PATH, "holdout_summary.csv"))
  cat("=========================================================\n")
}

## ========================================================== 6. plotting ===
SDI_COLS <- c("Global"          = "#1A1A1A",   # 近黑 —— 它是汇总,不是某一层
              "Low SDI"         = "#D81B60",   # 粉红(原珊瑚橙)
              "Low-middle SDI"  = "#F4A261",   # 橙(不变)
              "Middle SDI"      = "#C9A227",   # 深金(原来太浅,和橙也挨得近)
              "High-middle SDI" = "#2A9D8F",   # 青绿(不变)
              "High SDI"        = "#6A4C93")   # 紫(原深蓝灰)

make_forecast_plot <- function(res, disease_name, measure_name, sex_category) {

  d <- res %>%
    filter(Disease == disease_name, Measure == measure_name, Sex == sex_category) %>%
    mutate(SDI_Level = factor(SDI_Level, levels = SDI_LEVELS))
  if (!nrow(d)) return(NULL)

  hist <- filter(d, Type == "Actual")
  fut  <- filter(d, Type == "Forecast")
  split_yr <- if (COVID_STRATEGY == "truncate") TRAIN_END else max(hist$Year)

  ## bridge so the ribbon starts at the last training point, no visual gap
  bridge <- hist %>% filter(Year == split_yr) %>%
    mutate(Type = "Forecast",
           Lower_80 = Value, Upper_80 = Value,
           Lower_95 = Value, Upper_95 = Value)
  fut <- bind_rows(bridge, fut) %>% arrange(SDI_Level, Year)

  ylab <- unname(MEASURE_LABEL[disease_name])
  if (is.na(ylab)) ylab <- sprintf("Age-standardised rate (per 100,000)")

  cap <- if (COVID_STRATEGY == "truncate")
    sprintf("Solid: observed 1990-2023.  Dashed: forecast from a model trained on 1990-%d, with 80%% and 95%% prediction intervals.\n2020-2023 observed values are held out and shown for comparison.", TRAIN_END)
  else
    "Solid: observed 1990-2023.  Dashed: forecast to 2050 with 80% and 95% prediction intervals."

  ggplot() +
    geom_ribbon(data = fut, aes(Year, ymin = Lower_95, ymax = Upper_95, fill = SDI_Level),
                alpha = 0.13, colour = NA) +
    geom_ribbon(data = fut, aes(Year, ymin = Lower_80, ymax = Upper_80, fill = SDI_Level),
                alpha = 0.22, colour = NA) +
    geom_line(data = hist, aes(Year, Value, colour = SDI_Level), linewidth = 0.9) +
    geom_line(data = fut,  aes(Year, Value, colour = SDI_Level),
              linewidth = 0.9, linetype = "22") +
    geom_vline(xintercept = split_yr, linetype = "dashed", colour = "grey55") +
    scale_colour_manual(values = SDI_COLS, name = "SDI level") +
    scale_fill_manual(values = SDI_COLS, guide = "none") +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .05)),
                       labels = scales::comma) +
    scale_x_continuous(breaks = seq(1990, 2050, 10)) +
    labs(x = "Year", y = ylab, caption = cap) +
    theme_bw(base_size = 13) +
    theme(panel.grid.minor = element_blank(),
          legend.position  = "right",
          axis.title       = element_text(face = "bold"),
          plot.caption     = element_text(hjust = 0, colour = "grey30", size = 9))
}

combos <- all_forecast_results %>% distinct(Disease, Measure, Sex)
for (i in seq_len(nrow(combos))) {
  p <- make_forecast_plot(all_forecast_results,
                          combos$Disease[i], combos$Measure[i], combos$Sex[i])
  if (is.null(p)) next
  fn <- sprintf("Forecast_%s_%s_%s.png", combos$Disease[i], combos$Measure[i], combos$Sex[i])
  ggsave(file.path(OUT_PATH, fn), p, width = 9, height = 5.6, dpi = 300, bg = "white")
  cat("written:", fn, "\n")
}

cat("\nDone. Everything in:", OUT_PATH, "\n")
cat("Read sections [2] and the OUT-OF-SAMPLE CHECK above before using any figure.\n")
