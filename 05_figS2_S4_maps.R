# v8 (Nov 2026): British spelling in legends; output names follow supplement numbering
#   (S2 deaths, S3 prevalence, S4 incidence); show.legend = TRUE so that every
#   colour bin has a swatch in both legends (shared scale across diseases).
# figS_maps.R  — Supplementary maps (Death / Prevalence / Incidence), matched to Fig 1 style.
# Self-locating: searches under BASE for <Measure>_*.csv inside an 'analysis_data' folder,
# so it is robust to spaces in folder names and to the exact diabetes filename token.
# Each file is assumed to contain BOTH years (1990 & 2023) as age-standardized RATE.

library(dplyr); library(sf); library(ggplot2)
library(rnaturalearth); library(patchwork); library(RColorBrewer)

BASE    <- "raw_data"   # searches raw_data/analysis_data/
OUT_DIR <- "output/figS"
YEARS   <- c(1990, 2023)
N_BINS  <- 10
PALETTES <- c(COPD = "Blues", T2DM = "Reds")
TAGS <- c("A", "B", "C", "D")       # COPD_1990, COPD_2023, T2DM_1990, T2DM_2023
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

MEASURES <- list(
  list(id = "Deaths",     legend = "Age-standardised death rate\n(per 100,000)",     out = "FigS2_Deaths"),
  list(id = "Prevalence", legend = "Age-standardised prevalence\n(per 100,000)",     out = "FigS3_Prevalence"),
  list(id = "Incidence",  legend = "Age-standardised incidence rate\n(per 100,000)", out = "FigS4_Incidence")
)

# locate the COPD / diabetes file for a measure by recursive search --------
locate <- function(measure_id) {
  hits <- list.files(BASE, pattern = sprintf("^%s_.*\\.csv$", measure_id),
                     recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  hits <- hits[grepl("analysis_data", hits, fixed = TRUE)]
  list(COPD = hits[grepl("COPD",  basename(hits), ignore.case = TRUE)][1],
       T2DM = hits[grepl("Diab",  basename(hits), ignore.case = TRUE)][1])
}

# ---- report what was found before doing any work -------------------------
cat("Located files:\n")
for (m in MEASURES) { l <- locate(m$id)
  cat(sprintf("  %-11s COPD: %s\n              T2DM: %s\n", m$id,
              ifelse(is.na(l$COPD), "NOT FOUND", l$COPD),
              ifelse(is.na(l$T2DM), "NOT FOUND", l$T2DM))) }

pick_val <- function(df) { for (c in c("val", "asr")) if (c %in% names(df)) return(c)
  stop("no val/asr column; found: ", paste(names(df), collapse = ", ")) }

world <- ne_countries(scale = "medium", returnclass = "sf")
fix_names <- function(x) recode(x,
  "Democratic People's Republic of Korea" = "Dem. Rep. Korea",
  "Viet Nam" = "Vietnam",
  "Lao People's Democratic Republic" = "Lao PDR",
  "Micronesia (Federated States of)" = "Federated States of Micronesia",
  "Czechia" = "Czech Republic",
  "Republic of Moldova" = "Moldova",
  "United States of America" = "United States",
  "Bolivia (Plurinational State of)" = "Bolivia",
  "Venezuela (Bolivarian Republic of)" = "Venezuela",
  "Iran (Islamic Republic of)" = "Iran",
  "Syrian Arab Republic" = "Syria",
  "Congo" = "Republic of the Congo",
  "United Republic of Tanzania" = "Tanzania",
  "Cabo Verde" = "Republic of Cabo Verde",
  "Eswatini" = "Kingdom of eSwatini",
  "Sao Tome and Principe" = "S\u00e3o Tom\u00e9 and Principe",
  "Gambia" = "The Gambia",
  "T\u00fcrkiye" = "Turkey",
  .default = x)

build_measure <- function(m) {
  cat("\n==== ", m$id, " ====\n", sep = "")
  loc <- locate(m$id); slices <- list(); keys <- character()
  for (dk in c("COPD", "T2DM")) {
    p <- loc[[dk]]
    if (is.na(p)) { cat("  MISSING", m$id, dk, "-> skipping measure\n"); return(invisible(NULL)) }
    raw  <- read.csv(p, stringsAsFactors = FALSE)
    stopifnot("\u7f3a year \u5217" = "year" %in% names(raw))
    raw$location_name <- fix_names(raw$location_name)

    # narrow to Both sexes / Age-standardized / Rate (by *_name, else by id) ---
    keep_name <- function(d, col, v) if (col %in% names(d)) d[tolower(trimws(as.character(d[[col]]))) == v, , drop = FALSE] else d
    keep_like <- function(d, col, p) if (col %in% names(d)) d[grepl(p, tolower(as.character(d[[col]]))), , drop = FALSE] else d
    keep_id   <- function(d, col, i) if (col %in% names(d)) d[d[[col]] == i, , drop = FALSE] else d
    raw <- if ("sex_name"    %in% names(raw)) keep_name(raw, "sex_name", "both")               else keep_id(raw, "sex_id", 3)
    raw <- if ("age_name"    %in% names(raw)) keep_like(raw, "age_name", "age-standardized")   else keep_id(raw, "age_id", 27)
    raw <- if ("metric_name" %in% names(raw)) keep_name(raw, "metric_name", "rate")            else keep_id(raw, "metric_id", 3)
    vcol <- pick_val(raw)

    for (yr in YEARS) {
      sy <- raw[raw$year == yr, , drop = FALSE]
      stopifnot("\u67d0\u5e74\u4efd\u7f3a\u6570\u636e" = nrow(sy) > 0)
      if (any(duplicated(sy$location_name))) {
        d1 <- sy$location_name[duplicated(sy$location_name)][1]
        cat("  \u91cd\u590d\u4f8b (", d1, ") \u2014 \u6b8b\u7559\u884c\u5982\u4e0b\uff0c\u770b\u54ea\u5217\u5728\u53d8\uff1a\n", sep = "")
        print(utils::head(sy[sy$location_name == d1, ], 4))
        stop(sprintf("%s %s %d still >1 row/country \u2014 filter the varying column above.", m$id, dk, yr))
      }
      s <- sy[, c("location_name", "year", vcol)]; names(s)[3] <- "val"
      key <- paste(dk, yr, sep = "_"); keys <- c(keys, key); slices[[key]] <- s
      cat(sprintf("  %-10s n=%3d  ASR: %.1f - %.1f\n", key, nrow(s), min(s$val), max(s$val)))
    }
  }

  world_f <- world %>% filter(name_long %in% slices[[1]]$location_name)
  cat("  \u672a\u5339\u914d\u5230\u5730\u56fe:",
      length(setdiff(slices[[1]]$location_name, unique(world$name_long))), "\u4e2a\n")

  all_vals <- unlist(lapply(slices, `[[`, "val"))
  brks <- unique(quantile(all_vals, probs = seq(0, 1, length.out = N_BINS + 1)))
  brks[1] <- floor(min(all_vals)); brks[length(brks)] <- ceiling(max(all_vals))
  bin_labels <- paste0(round(brks[-length(brks)]), "\u2013", round(brks[-1]))
  stopifnot("\u6709\u7a7a\u5206\u7bb1" = all(table(cut(all_vals, brks, include.lowest = TRUE)) > 0))

  make_map <- function(key, tag, show_leg) {
    disease <- sub("_.*", "", key)
    s   <- slices[[key]] %>% mutate(bin = cut(val, brks, include.lowest = TRUE, labels = bin_labels))
    gdf <- left_join(world_f, s, by = c("name_long" = "location_name"))
    stopifnot("join \u540e\u884c\u6570\u53d8\u4e86" = nrow(gdf) == nrow(world_f))
    pal <- colorRampPalette(brewer.pal(9, PALETTES[[disease]])[2:9])(length(bin_labels))
    names(pal) <- bin_labels
    ggplot(gdf) +
      geom_sf(aes(fill = bin), colour = "grey35", linewidth = 0.07,
              show.legend = TRUE) +   # draw keys for every bin, incl. bins absent from this panel
      scale_fill_manual(values = pal, na.value = "grey92", drop = FALSE, name = m$legend,
                        guide = if (show_leg) guide_legend(reverse = TRUE, ncol = 1,
                                  keyheight = unit(3.5, "mm"), keywidth = unit(5, "mm")) else "none") +
      coord_sf(crs = "+proj=robin", expand = FALSE) +
      labs(title = tag) +
      theme_void(base_size = 11) +
      theme(plot.title = element_text(face = "bold", hjust = 0.02, size = 12),
            legend.title = element_text(size = 8, face = "bold"), legend.text = element_text(size = 7))
  }

  # panel layout follows Fig 1: rows = year, columns = disease
  #   A COPD 1990 | B T2DM 1990
  #   C COPD 2023 | D T2DM 2023
  keys <- c("COPD_1990", "T2DM_1990", "COPD_2023", "T2DM_2023")
  TAGS <- c("A", "B", "C", "D")
  # legend shown once per colour: C (COPD, blue) + D (T2DM, red) -> exactly 2 legends
  plots <- Map(make_map, keys, TAGS, c(FALSE, FALSE, TRUE, TRUE))
  fig <- (plots[[1]] | plots[[2]]) / (plots[[3]] | plots[[4]]) +
    plot_layout(guides = "collect") & theme(legend.position = "right")
  ggsave(file.path(OUT_DIR, paste0(m$out, ".pdf")), fig, width = 15, height = 8, device = cairo_pdf, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(m$out, ".png")), fig, width = 15, height = 8, dpi = 400, bg = "white")
  cat("  ->", m$out, ".pdf / .png\n", sep = "")
}

invisible(lapply(MEASURES, build_measure))
cat("\n\u5b8c\u6210 ->", normalizePath(OUT_DIR), "\n")
