###############################################################################
##  MAIN FIGURE v3 — COPD and type 2 diabetes DALY forecasts to 2030
##
##  CHANGES IN v3 (eClinicalMedicine submission)
##    - caption removed from the figure: the explanation lives in the
##      Figure 7 legend (journal: no titles or captions inside figures)
##    - PANEL_LABELS = "letters": the legend refers to (A) COPD and (B) type 2
##      diabetes, so the panels must carry A and B
##  Two panels, shared y scale, shared legend, shared centred caption.
##
##  Run AFTER ARIMA_forecast_COMPLETE_v2.R (END_YEAR <- 2030).
##  Reads all_forecast_results_FIXED.csv, so both panels always come from the
##  same run — no risk of pairing a stale panel with a fresh one.
##
##  CHANGES IN v2
##    - PANEL_LABELS switch (default "none", as requested)
##    - horizontal gap between the two panels
##    - caption centred
##
##  NOTE ON PANEL_LABELS
##  With "none" there is nothing on the figure telling the reader which panel
##  is which disease; they have to infer it from the order in the legend text.
##  Most journals require panel identifiers. "letters" is the safer default if
##  the figure is queried at submission.
##
##  NOTE ON COLOUR
##  One palette is shared across both panels so that a given SDI stratum is the
##  same colour in A and B — that is what makes the two diseases comparable at
##  a glance. The palette runs warm (low SDI) to cool (high SDI), which encodes
##  the ordinal nature of SDI while keeping six overlapping translucent bands
##  distinguishable. Colouring by disease instead would spend the colour
##  channel on something position already encodes, and would break the shared
##  legend.
###############################################################################

need <- c("tidyverse", "patchwork")
miss <- need[!need %in% rownames(installed.packages())]
if (length(miss))
  stop("Missing packages: ", paste(miss, collapse = ", "),
       '\nRun:  install.packages(c("', paste(miss, collapse = '","'), '"), type = "binary")')
suppressPackageStartupMessages({ library(tidyverse); library(patchwork) })

## ---------------------------------------------------------------- paths ---
BASE <- "."
IN   <- file.path(BASE, "output", "ARIMA", "all_forecast_results_FIXED.csv")
OUT  <- file.path(BASE, "output", "ARIMA")
stopifnot(file.exists(IN))

## ------------------------------------------------------------- settings ---
## "none"    no panel titles at all
## "letters" A / B only
## "full"    A + disease name
PANEL_LABELS <- "letters"   # legend says (A) COPD, (B) type 2 diabetes

PANEL_GAP <- 0.06        # width of the spacer between panels, relative units

SDI_LEVELS <- c("Global", "Low SDI", "Low-middle SDI",
                "Middle SDI", "High-middle SDI", "High SDI")

SDI_COLS <- c("Global"          = "#1A1A1A",
              "Low SDI"         = "#D81B60",
              "Low-middle SDI"  = "#F4A261",
              "Middle SDI"      = "#C9A227",
              "High-middle SDI" = "#2A9D8F",
              "High SDI"        = "#6A4C93")

TRAIN_END <- 2019
END_YEAR  <- 2030
SEX       <- "Both"

res <- read_csv(IN, show_col_types = FALSE) %>%
  filter(Disease == "DALYs", Sex == SEX) %>%
  mutate(SDI_Level = factor(SDI_Level, levels = SDI_LEVELS))

YMAX <- ceiling(max(c(res$Value, res$Upper_95), na.rm = TRUE) / 250) * 250
message("shared y max: ", YMAX)

## ----------------------------------------------------------------- panel --
make_panel <- function(meas, letter, disease_label, show_y_ticks) {

  d    <- filter(res, Measure == meas)
  hist <- filter(d, Type == "Actual")
  fut  <- filter(d, Type == "Forecast")

  bridge <- hist %>% filter(Year == TRAIN_END) %>%
    mutate(Type = "Forecast",
           Lower_80 = Value, Upper_80 = Value,
           Lower_95 = Value, Upper_95 = Value)
  fut <- bind_rows(bridge, fut) %>% arrange(SDI_Level, Year)

  ttl <- switch(PANEL_LABELS,
                none    = NULL,
                letters = letter,
                full    = paste(letter, disease_label),
                NULL)

  p <- ggplot() +
    geom_ribbon(data = fut, aes(Year, ymin = Lower_95, ymax = Upper_95, fill = SDI_Level),
                alpha = 0.12, colour = NA) +
    geom_ribbon(data = fut, aes(Year, ymin = Lower_80, ymax = Upper_80, fill = SDI_Level),
                alpha = 0.22, colour = NA) +
    geom_line(data = hist, aes(Year, Value, colour = SDI_Level), linewidth = 0.85) +
    geom_line(data = fut,  aes(Year, Value, colour = SDI_Level),
              linewidth = 0.85, linetype = "22") +
    geom_vline(xintercept = TRAIN_END, linetype = "dashed", colour = "grey55",
               linewidth = 0.45) +
    scale_colour_manual(values = SDI_COLS, name = "SDI level") +
    scale_fill_manual(values = SDI_COLS, guide = "none") +
    scale_y_continuous(limits = c(0, YMAX), breaks = seq(0, YMAX, 500),
                       labels = scales::comma,
                       expand = expansion(mult = c(0, 0.02))) +
    scale_x_continuous(breaks = seq(1990, END_YEAR, 10),
                       limits = c(1990, END_YEAR),
                       expand = expansion(mult = c(0.02, 0.02))) +
    labs(title = ttl, x = NULL, y = NULL) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          plot.title       = element_text(face = "bold", size = 12, hjust = 0),
          axis.text        = element_text(colour = "black"),
          plot.margin      = margin(4, 4, 4, 4))

  if (!show_y_ticks)
    p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  p
}

pA <- make_panel("COPD",     "A", "Chronic obstructive pulmonary disease", TRUE)
pB <- make_panel("Diabetes", "B", "Type 2 diabetes",                       FALSE)

## no caption on the figure: the text is in the Figure 7 legend

## gap between panels via a spacer column
fig <- (pA + plot_spacer() + pB) +
  plot_layout(widths = c(1, PANEL_GAP, 1), guides = "collect") +
  plot_annotation(theme = theme(plot.margin = margin(6, 6, 6, 6))) &
  theme(legend.position   = "right",
        legend.title      = element_text(face = "bold", size = 11),
        legend.text       = element_text(size = 10),
        legend.key.height = unit(1, "lines"))

## one shared y-axis title down the left
fig <- wrap_elements(fig) +
  labs(tag = "Age-standardised DALY rate (per 100,000)") +
  theme(plot.tag = element_text(size = 12, face = "bold", angle = 90),
        plot.tag.position = "left")

ggsave(file.path(OUT, "Fig_Forecast_COPD_T2DM_2030.png"),
       fig, width = 13, height = 5.2, dpi = 300, bg = "white")
ggsave(file.path(OUT, "Fig_Forecast_COPD_T2DM_2030.pdf"),
       fig, width = 13, height = 5.2, bg = "white")
message("written: ", file.path(OUT, "Fig_Forecast_COPD_T2DM_2030.png"))

if (PANEL_LABELS == "none")
  message("NOTE: panel labels are off. Nothing on the figure identifies which\n",
          "      panel is which disease. Set PANEL_LABELS <- \"letters\" if the\n",
          "      journal requires panel identifiers.")

## ------------------------------------------------- numbers for the text ---
tbl <- res %>%
  filter((Type == "Actual"   & Year %in% c(1990, 2023)) |
         (Type == "Forecast" & Year == END_YEAR)) %>%
  mutate(key = ifelse(Type == "Actual", paste0("obs", Year), "fc")) %>%
  select(Measure, SDI_Level, key, Value, Lower_95, Upper_95) %>%
  pivot_wider(names_from = key, values_from = c(Value, Lower_95, Upper_95)) %>%
  transmute(Measure, SDI_Level,
            yr1990        = round(Value_obs1990, 1),
            yr2023        = round(Value_obs2023, 1),
            pct_1990_2023 = round(100 * (Value_obs2023 / Value_obs1990 - 1), 1),
            fc2030        = round(Value_fc, 1),
            lo95          = round(Lower_95_fc, 1),
            hi95          = round(Upper_95_fc, 1),
            PI_width_pct  = round(100 * (Upper_95_fc - Lower_95_fc) / Value_fc, 0),
            pct_2023_2030 = round(100 * (Value_fc / Value_obs2023 - 1), 1)) %>%
  arrange(Measure, SDI_Level)

cat("\n=== numbers used in the Results text ===\n")
print(as.data.frame(tbl))
write_csv(tbl, file.path(OUT, "table_for_results_text.csv"))

## did observed 2020-2023 sit BELOW the projected path in every stratum?
## (the Results text currently says "across all strata" for COPD — verify)
hold <- file.path(OUT, "holdout_2020_2023.csv")
if (file.exists(hold)) {
  hv <- read_csv(hold, show_col_types = FALSE) %>%
    filter(Disease == "DALYs") %>%
    group_by(Measure, SDI_Level) %>%
    summarise(n_below = sum(obs < pred), n = n(), .groups = "drop")
  cat("\n=== held-out years falling BELOW the projected path ===\n")
  print(as.data.frame(hv))
  cat("If COPD is not n_below == n everywhere, drop \"across all strata\"\n",
      "from the Results paragraph.\n", sep = "")
}
