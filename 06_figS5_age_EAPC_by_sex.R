# figS_age_eapc_by_sex.R
# Age-specific EAPC of DALY rate by sex, COPD (blue) and T2DM (red), Global, 1990-2023.
# Self-locates the two *_ALL_AGES_1990_2023.csv EAPC files (COPD + Diabetes) under BASE.
# Shows the female COPD countercurrent concentrated at the oldest ages.

library(dplyr); library(ggplot2); library(patchwork)

BASE    <- "raw_data"
OUT_DIR <- "output/figS"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

AGES <- c("15-19 years","20-24 years","25-29 years","30-34 years","35-39 years",
          "40-44 years","45-49 years","50-54 years","55-59 years","60-64 years",
          "65-69 years","70-74 years","75-79 years","80-84 years","85-89 years",
          "90-94 years","95+ years")

find <- function(key) {
  h <- list.files(BASE, pattern = sprintf("EAPC_%s_DALYs_ALL_AGES_1990_2023\\.csv$", key),
                  recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (!length(h)) stop("not found: EAPC_", key, "_DALYs_ALL_AGES_...  under ", BASE)
  h[1]
}

load_age <- function(path, disease) {
  read.csv(path, stringsAsFactors = FALSE) |>
    filter(location_name == "Global", sex_name %in% c("Female","Male"), age_group %in% AGES) |>
    transmute(disease = disease,
              age = factor(age_group, levels = AGES),
              sex = sex_name,
              eapc = as.numeric(eapc),
              lo = as.numeric(eapc_lower), hi = as.numeric(eapc_upper))
}

panel <- function(df, cols, title) {
  ggplot(df, aes(age, eapc, group = sex, colour = sex, fill = sex)) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey40") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.6) +
    scale_colour_manual(values = cols, name = "Sex") +
    scale_fill_manual(values = cols, name = "Sex") +
    labs(title = title, x = "Age group (years)",
         y = "EAPC of age-specific DALY rate (%)") +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 12),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          legend.position = c(0.14, 0.16), legend.background = element_blank())
}

copd <- load_age(find("COPD"),     "COPD")
t2dm <- load_age(find("Diabetes"), "T2DM")

pA <- panel(copd, c(Female = "#9ECAE1", Male = "#08519C"), "A  COPD")
pB <- panel(t2dm, c(Female = "#FC9272", Male = "#A50F15"), "B  Type 2 diabetes")

fig <- pA | pB
ggsave(file.path(OUT_DIR, "FigS_age_EAPC_by_sex.pdf"), fig, width = 12, height = 5, device = cairo_pdf, bg = "white")
ggsave(file.path(OUT_DIR, "FigS_age_EAPC_by_sex.png"), fig, width = 12, height = 5, dpi = 400, bg = "white")

# console check: where each female curve crosses zero
for (d in list(copd, t2dm)) {
  f <- d |> filter(sex == "Female")
  cat(unique(d$disease), "- female EAPC>0 at:",
      paste(as.character(f$age[f$eapc > 0]), collapse = ", "), "\n")
}
cat("saved -> ", normalizePath(OUT_DIR), "\n")
