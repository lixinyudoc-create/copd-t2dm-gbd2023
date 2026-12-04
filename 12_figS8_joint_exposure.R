# =============================================================================
# Figure S8. Country-level exposure to household air pollution and high BMI
#            by co-occurrence pattern, 2023
#
# Input : FigS8_source_data.csv  (same folder as this script; 204 countries)
#         columns: country, location_id, pattern_2023, hap_sev_2023,
#                  bmi_sev_2023, sdi_2023, sdi_quintile_2023,
#                  hap_tertile, bmi_tertile
#         SEV = GBD 2023 age-standardised summary exposure value, both sexes
#         SDI quintiles = quintiles of the 2023 SDI distribution across the
#                         204 countries (not GBD's fixed cut-points)
# Output: FigS8_joint_exposure_HAP_BMI_2023.jpg / .pdf
#         FigS8_statistics.txt  (Spearman rho, tertile counts, logistic models)
# Run   : source("<path>/FigS8_joint_exposure.R")  - finds the csv automatically
# =============================================================================
library(ggplot2)

## Locate the source data: (1) the folder of this script when source()d,
## (2) the working directory, (3) a search below the working directory,
## (4) a file-picker window. Outputs are written next to the csv.
find_src <- function(f = "FigS8_source_data.csv") {
  here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NA)
  cand <- c(if (!is.na(here)) file.path(here, f), file.path(getwd(), f),
            list.files(getwd(), pattern = "^FigS8_source_data.*\\.csv$",
                       recursive = TRUE, full.names = TRUE))
  cand <- cand[file.exists(cand)]
  if (length(cand)) return(normalizePath(cand[1]))
  message("Cannot find ", f, " - please select it in the window.")
  file.choose()
}
SRC <- find_src()
setwd(dirname(SRC)); message("Using: ", SRC, "\nOutputs written to: ", getwd())
d <- read.csv(SRC, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(nrow(d) == 204)

PAT  <- c("Dual-high", "COPD-dominant", "Diabetes-dominant", "Dual-low")
COL  <- c("Dual-high" = "#5b2d82", "COPD-dominant" = "#2166ac",
          "Diabetes-dominant" = "#b2182b", "Dual-low" = "#a6a6a6")
SHP  <- c("Dual-high" = 23, "COPD-dominant" = 21, "Diabetes-dominant" = 22, "Dual-low" = 21)
SIZE <- c("Dual-high" = 3.0, "COPD-dominant" = 2.1, "Diabetes-dominant" = 2.1, "Dual-low" = 2.1)
QUIN <- c("Low", "Low-middle", "Middle", "High-middle", "High")

d$pattern_2023 <- factor(d$pattern_2023, levels = PAT)

## tertile cut-points of each SEV across all 204 countries (dashed lines)
hap_cut <- quantile(d$hap_sev_2023, c(1/3, 2/3))
bmi_cut <- quantile(d$bmi_sev_2023, c(1/3, 2/3))

## ---- stack "All countries" + the five SDI quintiles as six panels ----------
panels <- c("All countries", paste(QUIN, "SDI quintile"))
stack <- rbind(transform(d, panel = panels[1]),
               transform(d, panel = paste(d$sdi_quintile_2023, "SDI quintile")))
info <- do.call(rbind, lapply(seq_along(panels), function(i) {
  g <- stack[stack$panel == panels[i], ]
  rho <- cor(g$hap_sev_2023, g$bmi_sev_2023, method = "spearman")
  data.frame(panel = panels[i], n = nrow(g),
             dh = sum(g$pattern_2023 == "Dual-high"), rho = rho,
             title = sprintf("%s   %s (n=%d; dual-high %d)", LETTERS[i], panels[i],
                             nrow(g), sum(g$pattern_2023 == "Dual-high")))
}))
## rho is not shown for the high-SDI quintile (household air pollution ~0)
info$rho_lab <- ifelse(info$panel == "High SDI quintile",
                       "\u03c1 not estimated\n(household air pollution ≈ 0)",
                       sprintf("ρ = %.2f", info$rho))
stack$panel <- factor(stack$panel, levels = panels, labels = info$title)
info$panel  <- factor(info$panel,  levels = panels, labels = info$title)

## draw dual-low first and dual-high last so that dual-high sits on top
stack <- stack[order(match(stack$pattern_2023, rev(PAT))), ]

p <- ggplot(stack, aes(hap_sev_2023, bmi_sev_2023)) +
  geom_vline(xintercept = hap_cut, linetype = "dashed", colour = "grey80", linewidth = 0.4) +
  geom_hline(yintercept = bmi_cut, linetype = "dashed", colour = "grey80", linewidth = 0.4) +
  geom_point(aes(fill = pattern_2023, shape = pattern_2023, size = pattern_2023),
             colour = "white", stroke = 0.5) +
  geom_text(data = info, aes(x = Inf, y = Inf, label = rho_lab),
            hjust = 1.05, vjust = 1.3, size = 3.1, colour = "grey20", lineheight = 0.95) +
  { if (packageVersion("ggplot2") >= "3.5.0")
      facet_wrap(~ panel, ncol = 3, axes = "all", axis.labels = "margins")
    else facet_wrap(~ panel, ncol = 3) } +
  scale_fill_manual(values = COL, breaks = PAT, name = NULL) +
  scale_shape_manual(values = SHP, breaks = PAT, name = NULL) +
  scale_size_manual(values = SIZE, breaks = PAT, name = NULL) +
  labs(x = "Household air pollution SEV, 2023", y = "High BMI SEV, 2023") +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0, size = 9.5),
        axis.line  = element_line(colour = "grey55", linewidth = 0.4),
        axis.ticks = element_line(colour = "grey55"),
        axis.text  = element_text(colour = "grey25"),
        legend.position = "bottom",
        legend.text = element_text(size = 9.5),
        panel.spacing = unit(0.8, "lines"))

ggsave("FigS8_joint_exposure_HAP_BMI_2023.jpg", p, width = 11, height = 7.4,
       dpi = 300, device = "jpeg", quality = 95, bg = "white")
ggsave("FigS8_joint_exposure_HAP_BMI_2023.pdf", p, width = 11, height = 7.4,
       device = cairo_pdf, bg = "white")
if (interactive()) print(p)

## ---- statistics reported in the text and caption ---------------------------
sink("FigS8_statistics.txt", split = TRUE)
cat("Tertile cut-points  HAP:", round(hap_cut, 2), "  BMI:", round(bmi_cut, 2), "\n\n")
cat("Spearman rho by panel\n"); print(info[, c("n", "dh", "rho")], digits = 3, row.names = FALSE)

dh <- d[d$pattern_2023 == "Dual-high", ]
cat("\nDual-high countries by HAP x BMI tertile\n")
print(table(HAP = factor(dh$hap_tertile, c("Low", "Middle", "High")),
            BMI = factor(dh$bmi_tertile, c("Low", "Middle", "High"))))
cat("\nTop tertile of both exposures:\n")
print(d$country[d$hap_tertile == "High" & d$bmi_tertile == "High"])

d$dual_high <- as.integer(d$pattern_2023 == "Dual-high")
d$zHAP <- as.numeric(scale(d$hap_sev_2023))
d$zBMI <- as.numeric(scale(d$bmi_sev_2023))
d$zSDI <- as.numeric(scale(d$sdi_2023))
or_tab <- function(m) {
  ci <- suppressMessages(confint.default(m))          # Wald CI
  round(cbind(OR = exp(coef(m)), lower = exp(ci[, 1]), upper = exp(ci[, 2]),
              p = summary(m)$coefficients[, 4]), 3)
}
m1 <- glm(dual_high ~ zHAP + zBMI + zSDI, family = binomial, data = d)
m2 <- glm(dual_high ~ zHAP * zBMI + zSDI, family = binomial, data = d)
cat("\nLogistic regression, main effects (OR per SD)\n"); print(or_tab(m1))
cat("\nLogistic regression, with product term\n");       print(or_tab(m2))

## Partial Spearman correlation between the two SEVs, adjusted for SDI:
## ranks of each SEV regressed on a cubic polynomial in SDI rank, then the
## residuals correlated; 95% CI from 2000 bootstrap resamples (percentile).
partial_rho <- function(dd, degree) {
  rs <- rank(dd$sdi_2023)
  e1 <- resid(lm(rank(dd$hap_sev_2023) ~ poly(rs, degree, raw = TRUE)))
  e2 <- resid(lm(rank(dd$bmi_sev_2023) ~ poly(rs, degree, raw = TRUE)))
  cor(e1, e2)
}
set.seed(2023)
cat("\nPartial Spearman correlation HAP-BMI, adjusted for SDI\n")
for (deg in c(3, 1)) {
  est  <- partial_rho(d, deg)
  boot <- replicate(2000, partial_rho(d[sample(nrow(d), replace = TRUE), ], deg))
  cat(sprintf("  %-6s SDI: rho = %.2f (95%% CI %.2f to %.2f)\n",
              ifelse(deg == 3, "cubic", "linear"), est,
              quantile(boot, 0.025), quantile(boot, 0.975)))
}
sink()
