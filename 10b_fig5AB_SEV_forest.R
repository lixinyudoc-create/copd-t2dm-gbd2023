# =============================================================================
# Fig 5A–B — SEV forest, reference style (layout of forest_reference_v7.R)  v9
#
# v9 (Dec 2026): 风险名称与 Fig 4 / Fig 5C–D / 附表统一
#   * Occupational particulate matter → Occupational particulate matter, gases, and fumes
#   * High body mass index → High body-mass index
#   * 标签区加宽 (LAB_W 1.25 → 1.55) 容纳较长名称
#   * 自动查找输入文件,不需要 setwd();直接点 Source 运行
#
# Change vs v7: estimates are now rate ratios of the age-standardised DALY rate
# per between-country SD of each risk's summary exposure value (SEV), SDI-
# adjusted gamma GLM (from sev_reanalysis.R), replacing the circular per-SD
# negative-binomial model on risk-attributable DALY rates. Factor sets are fixed
# (six shared risks + disease-specific risks) instead of chosen by significance,
# so panels A/B match panels C/D row for row. No caption or asterisks in the
# figure: model description and significance go in the figure legend.
# Input (same folder): SEV_results_fig5_v3.csv
# =============================================================================
library(tidyverse)
library(patchwork)

## ----------------------------------------------------------------- setup ----

## ---- 自动查找输入文件(不用 setwd)------------------------------------------
## 依次在:当前工作目录、下载、桌面 Co-occurred 文件夹(含子文件夹)里找;
## 都找不到就弹窗让你手动选。
find_input <- function(name, folder_hint = NULL, check = NULL) {
  roots <- unique(c(getwd(), path.expand("~/Downloads"),
                    path.expand("~/Desktop/Co-occurred"), path.expand("~/Desktop")))
  roots <- roots[dir.exists(roots)]
  for (r in roots) {
    hits <- list.files(r, pattern = paste0("^", gsub(".", "\\.", name, fixed = TRUE), "$"),
                       recursive = (r != path.expand("~/Desktop")), full.names = TRUE)
    if (!is.null(folder_hint) && !length(hits)) {
      dirs <- list.dirs(r, recursive = (r != path.expand("~/Desktop")))
      dirs <- dirs[basename(dirs) == folder_hint]
      hits <- unlist(lapply(dirs, list.files, pattern = "\\.csv$", full.names = TRUE))
    }
    if (!is.null(check)) hits <- Filter(check, hits)
    if (length(hits)) {
      hits <- hits[order(file.mtime(hits), decreasing = TRUE)]
      message("找到 ", name, ":\n  ", hits[1])
      return(hits[1])
    }
  }
  message("没有自动找到 ", name, ",请在弹出的窗口里选择这个文件")
  file.choose()
}

## 输入文件:与正文和 Table S5 一致的版本(SEV_results_fig5_v3.csv)。
## 不要用 SEV_results_fig5_rebuilt.csv:它的置信区间与 S5 和正文不一致。
FOREST_FILE <- find_input("SEV_results_fig5_v3.csv")
OUT         <- dirname(FOREST_FILE)          # 图存到输入文件所在的文件夹
YEAR        <- 2023
MODEL       <- "SDI-adjusted"

COMMON   <- c("Secondhand smoke", "Smoking", "Household air pollution from solid fuels",
              "Ambient particulate matter pollution", "High temperature", "Low temperature")
SPECIFIC <- list(COPD = c("Ambient ozone pollution",
                          "Occupational particulate matter, gases, and fumes"),
                 T2DM = c("High body-mass index", "Low physical activity", "Diet low in fruits"))

## ---- geometry knobs (as v7) ------------------------------------------------
LEFT_LIM <- 0.50
LAB_W    <- 1.55
RR_GAP   <- 0.04
RR_W     <- 0.55
TXT_SZ   <- 3.0
LEG_Y    <- c(-1.05, -1.70)
LEG_HALF <- 0.045

disp_name <- c(COPD = "COPD", T2DM = "Type 2 diabetes")
pal       <- c(COPD = "#2166ac", T2DM = "#b2182b")
shp       <- c(COPD = 15, T2DM = 16)

nice_label <- c(
  "Secondhand smoke" = "Secondhand smoke", "Smoking" = "Smoking",
  "Household air pollution from solid fuels" = "Household air pollution",
  "Ambient particulate matter pollution" = "Ambient particulate matter",
  "High temperature" = "High temperature", "Low temperature" = "Low temperature",
  "Ambient ozone pollution" = "Ambient ozone pollution",
  "Occupational particulate matter, gases, and fumes" = "Occupational particulate matter, gases, and fumes",
  "High body-mass index" = "High body-mass index",
  "Low physical activity" = "Low physical activity",
  "Diet low in fruits" = "Diet low in fruits")

## ------------------------------------------------------------- read data ----
stopifnot(file.exists(FOREST_FILE))
mod <- read.csv(FOREST_FILE, stringsAsFactors = FALSE) %>%
  filter(year == YEAR, model == MODEL) %>%
  transmute(Disease = disease, Risk_Factor = risk, est = RR, lo, hi,
            label  = unname(nice_label[risk]),
            rr_str = sprintf("%.2f (%.2f\u2013%.2f)%s", RR, lo, hi,
                             ifelse(p_FDR < 0.05, "*", "")))   # * = BH-FDR < 0.05
stopifnot(!anyNA(mod$label))

## ------------------------------------------------------- shared geometry ----
DATA_MIN <- LEFT_LIM
DATA_MAX <- ceiling(max(mod$hi, na.rm = TRUE) * 5) / 5
W        <- DATA_MAX - DATA_MIN

X_TXT   <- DATA_MIN - LAB_W * W
X_RR    <- DATA_MAX + RR_GAP * W
X_RIGHT <- DATA_MAX + (RR_GAP + RR_W) * W

brk <- seq(0.6, DATA_MAX, by = 0.2)
brk <- brk[brk >= DATA_MIN & brk <= DATA_MAX]

## ------------------------------------------------------------ build rows ----
build <- function(dis) {
  cm <- mod %>% filter(Disease == dis, Risk_Factor %in% COMMON) %>%
    arrange(match(Risk_Factor, COMMON))
  sp <- mod %>% filter(Disease == dis, Risk_Factor %in% SPECIFIC[[dis]]) %>%
    arrange(match(Risk_Factor, SPECIFIC[[dis]]))
  bind_rows(
    tibble(label = "Common risk factors", is_hdr = TRUE),
    cm %>% transmute(label, is_hdr = FALSE, est, lo, hi, rr_str),
    tibble(label = sprintf("Risk factors specific to %s",
                           c(COPD = "COPD", T2DM = "type 2 diabetes")[[dis]]), is_hdr = TRUE),
    sp %>% transmute(label, is_hdr = FALSE, est, lo, hi, rr_str)
  ) %>% mutate(slot = row_number())
}

## group headers use the same style as the strip labels of panels C/D (bold, 10 pt)
HDR_PT <- 10

## one y frame for every panel -> axes and header rules always align
N_MAX <- max(nrow(build("COPD")), nrow(build("T2DM")))
Y_TOP <- N_MAX + 1.7
Y_LO  <- min(LEG_Y) - 0.55

panel <- function(dis, show_axis = TRUE, show_legend = FALSE) {
  rows <- build(dis) %>% mutate(y = N_MAX - slot + 1)
  pts  <- rows %>% filter(!is_hdr)
  hdr_y <- N_MAX                      # height of the first row, all panels

  ax_y   <- 0.28
  tick_h <- 0.20

  g <- ggplot() +
    annotate("segment", x = X_TXT, xend = X_RIGHT,
             y = hdr_y + 0.60, yend = hdr_y + 0.60,
             colour = "grey20", linewidth = 0.5) +
    annotate("text", x = X_RR, y = hdr_y + 1.15, label = "RR (95% CI)",
             hjust = 0, fontface = "bold", size = 3.2) +
    annotate("segment", x = 1, xend = 1, y = ax_y, yend = hdr_y + 0.45,
             colour = "grey30", linewidth = 0.4) +
    geom_errorbarh(data = pts, aes(y = y, xmin = lo, xmax = hi),
                   height = 0, linewidth = 0.6, colour = pal[[dis]]) +
    geom_point(data = pts, aes(x = est, y = y),
               size = 2.4, shape = shp[[dis]], colour = pal[[dis]]) +
    geom_text(data = filter(rows, !is_hdr),
              aes(x = X_TXT + 0.05 * W, y = y, label = label),
              hjust = 0, size = TXT_SZ, colour = "grey10") +
    geom_text(data = filter(rows, is_hdr),
              aes(x = X_TXT, y = y, label = label),
              hjust = 0, fontface = "bold", size = HDR_PT / .pt, colour = "grey10") +
    geom_text(data = pts, aes(x = X_RR, y = y, label = rr_str),
              hjust = 0, size = TXT_SZ, colour = "grey10")

  if (show_axis) {
    g <- g +
      annotate("segment", x = min(brk), xend = max(brk),
               y = ax_y, yend = ax_y, colour = "grey20", linewidth = 0.4) +
      annotate("segment", x = brk, xend = brk,
               y = ax_y, yend = ax_y - tick_h,
               colour = "grey20", linewidth = 0.4) +
      annotate("text", x = brk, y = ax_y - tick_h - 0.30,
               label = sprintf("%.1f", brk), size = 2.9, colour = "grey10")
  }

  if (show_legend) {
    lx_sym <- X_RR + 0.02 * W
    lx_txt <- lx_sym + LEG_HALF * W + 0.05 * W
    for (i in 1:2) {
      d <- c("COPD", "T2DM")[i]
      g <- g +
        annotate("segment",
                 x = lx_sym - LEG_HALF * W, xend = lx_sym + LEG_HALF * W,
                 y = LEG_Y[i], yend = LEG_Y[i],
                 colour = pal[[d]], linewidth = 0.6) +
        annotate("point", x = lx_sym, y = LEG_Y[i],
                 shape = shp[[d]], colour = pal[[d]], size = 2.4) +
        annotate("text", x = lx_txt, y = LEG_Y[i], label = disp_name[[d]],
                 hjust = 0, size = TXT_SZ, fontface = "bold", colour = "grey10")
    }
  }

  g +
    scale_x_continuous() +
    scale_y_continuous() +
    ## identical window for every panel; clip off so text tails can render
    coord_cartesian(xlim = c(X_TXT, X_RIGHT), ylim = c(Y_LO, Y_TOP),
                    clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_void(base_size = 11) +
    theme(plot.margin = margin(6, 4, 2, 4))
}

## ------------------------------------------------------------- assemble ----
library(patchwork)
h <- panel("COPD", TRUE, FALSE) + panel("T2DM", TRUE, TRUE)
ggsave(file.path(OUT, sprintf("Fig5AB_SEV_forest_%s.png", YEAR)), h,
       width = 13.0, height = 5.3, dpi = 300, bg = "white")
ggsave(file.path(OUT, sprintf("Fig5AB_SEV_forest_%s.pdf", YEAR)), h,
       width = 13.0, height = 5.3, bg = "white", device = cairo_pdf)
message("\n完成。图已保存到:\n  ", file.path(OUT, sprintf("Fig5AB_SEV_forest_%s.png / .pdf", YEAR)))
if (interactive()) print(h)
